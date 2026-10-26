"""HG3 (HG-10): asymptotic expansions with sectors and remainder bounds (HGE-1 §7, §12.3, §12.7; DLMF 13.7,
15.8, 15.10)."""

import math

import mpmath
import pytest

from wolfsymb import (I, gamma, hypergeometric1F1, hypergeometric2F1, hypergeometricPFQ, hypergeometricU, rational,
                      symbol, symbols)
from wolfsymb.errors import BranchRequired, NoCertifiedMethod, UnsupportedDomainError
from wolfsymb.hypergeom import hyper_asymptotic, hyper_germ
from wolfsymb.hypergeom.continuation import arb_jet, qqi

z = symbol("z")
x = symbol("x")


def ref_mpc(F, zv, digits=40):
    return arb_jet(F, zv, 1, digits)[0].to_mpc(digits + 10)


def test_u_leading_term_symbolic():
    """HGE-1 §12.3: U(a, b, x) ~ x^(-a) in a stated large-positive-x sector."""
    a, b = symbols("a b")
    A = hyper_asymptotic(hypergeometricU(a, b, x), x, "infinity", direction=0, terms=3)
    assert A.leading == x ** (-a)
    assert A.sector.contains(0.0) and A.sector.contains(1.4 * math.pi) and not A.sector.contains(1.6 * math.pi)
    assert sorted(A.stokes_lines) == [-math.pi, math.pi]
    assert "a - b + 1" in str(A.formal_series) or "a - b" in str(A.formal_series)


@pytest.mark.parametrize("zv", [30, 40 * I, 25 - 25 * I, 100, 18 + 5 * I])
def test_kummer_u_certified_sector(zv):
    """In |ph z| <= pi/2 with |z| >= 2|b - 2a| the DLMF 13.7.5 bound is certified and contains Arb's value."""
    a, b = rational(1, 3), rational(5, 2)
    U = hypergeometricU(a, b, z)
    th = math.atan2(float(qqi(zv).im), float(qqi(zv).re))
    for n in (4, 8, 12):
        A = hyper_asymptotic(U, z, direction=th, terms=n)
        assert A.remainder_bound.kind == "certified"
        v, bd = A.evaluate(zv, 30)
        with mpmath.workdps(50):
            err = abs(v - ref_mpc(U, zv))
        assert bd is not None and err <= bd


def test_kummer_u_outside_certified_region():
    a, b = rational(1, 3), rational(5, 2)
    U = hypergeometricU(a, b, z)
    A = hyper_asymptotic(U, z, direction=0.9 * math.pi, terms=10)
    assert A.remainder_bound.kind == "heuristic"
    assert A.sector.contains(0.9 * math.pi)
    v, est = A.evaluate(-30 + 3 * I, 30)
    with mpmath.workdps(50):
        err = abs(v - ref_mpc(U, -30 + 3 * I))
    assert err < 100 * est            # an estimate, not an enclosure
    with pytest.raises(NoCertifiedMethod):
        hyper_asymptotic(U, z, direction=0.9 * math.pi, terms=10, require_remainder_bound=True)
    # inside the certified sector but |z| < 2|b - 2a|: no bound at that point
    A0 = hyper_asymptotic(hypergeometricU(rational(1, 3), 30, z), z, direction=0, terms=5)
    assert A0.remainder_bound.at(20) is None


def test_kummer_m_two_term_expansion_and_stokes():
    a, b = rational(1, 3), rational(5, 2)
    M = hypergeometric1F1(a, b, z)
    for zv, th in ((40, 0.0), (40 * I, math.pi / 2), (-40 + I, math.pi - 0.025)):
        A = hyper_asymptotic(M, z, direction=th, terms=12)
        assert A.remainder_bound.kind == "heuristic" and A.trust == "heuristic"
        v, est = A.evaluate(zv, 30)
        with mpmath.workdps(50):
            r = ref_mpc(M, zv)
            assert abs(v - r) / abs(r) < 1e-8
    up = hyper_asymptotic(M, z, direction=0.5, terms=4)
    lo = hyper_asymptotic(M, z, direction=-0.5, terms=4)
    assert "exp(1/3 * I * pi)" in str(up.formal_series).replace(" ", "").replace("1/3*I*pi", "1/3 * I * pi") or \
        str(up.formal_series) != str(lo.formal_series)
    assert 0.0 in up.stokes_lines and up.sector.contains(1.4 * math.pi) and lo.sector.contains(-1.4 * math.pi)


def test_2f1_infinity_symbolic_constants():
    a, b, c = symbols("a b c")
    A = hyper_asymptotic(hypergeometric2F1(a, b, c, z), z, "infinity", terms=2)
    s = str(A.formal_series)
    assert "Gamma(b - a)" in s and "(-z)^(-a)" in s
    assert set(A.connection_constants) == {"B1", "B2"}
    assert any("not an integer" in v for v in A.validity)


@pytest.mark.parametrize("abc", [(rational(1, 3), rational(-2, 7), rational(5, 4)),
                                 (rational(1, 3), rational(4, 3), rational(5, 2)),      # a - b = -1: logs
                                 (rational(1, 2), rational(1, 2), 1),                   # a = b: double exponent
                                 (rational(1, 4), rational(9, 4), rational(1, 3))])     # a - b = -2
def test_hb04_2f1_at_infinity_certified(abc):
    """H-B04: z ~ oo with integer and non-integer a - b. The expansion (logarithmic when resonant) converges for
    |z| > 1 with a certified remainder; it contains Arb's value (Arb given the exact integer-difference flags)."""
    F = hypergeometric2F1(*abc, z)
    A = hyper_asymptotic(F, z, "infinity", terms=14, digits=30)
    assert A.remainder_bound.kind == "certified"
    resonant = (abc[0] - abc[1]).to_python() == int((abc[0] - abc[1]).to_python())
    assert ("log" in str(A.formal_series)) == resonant
    for zv in (-20, 10 * I, 30, rational(-7, 2) + 5 * I, 12 - 9 * I):
        v, bd = A.evaluate(zv, 30)
        with mpmath.workdps(50):
            err = abs(v - ref_mpc(F, zv))
        assert err <= bd * (1 + 1e-6) + mpmath.mpf(10) ** -25, (zv, err, bd)


def test_hb04_near_resonant_by_transport():
    """a - b = -1 + 1e-20: the connection formula cancels catastrophically; ODE transport does not care."""
    a = rational(1, 3)
    b = a + 1 + rational(1, 10**20)
    F = hypergeometric2F1(a, b, rational(5, 2), z)
    for zv in (-50, 40 * I):
        g = hyper_germ(F, at=zv, digits=40)
        assert g.value.agrees(arb_jet(F, zv, 1, 60)[0], 38)


@pytest.mark.parametrize("abc", [(rational(1, 3), rational(-2, 7), rational(5, 4)),
                                 (rational(1, 3), rational(2, 3), 1),                  # c - a - b = 0: log(1-z)
                                 (rational(1, 3), rational(2, 3), 3)])                 # c - a - b = 2
def test_2f1_at_one(abc):
    F = hypergeometric2F1(*abc, z)
    A = hyper_asymptotic(F, z, 1, terms=12)
    assert A.remainder_bound.kind == "certified"
    for zv in (rational(9, 10) + I / 10, rational(6, 5) - I / 5, rational(4, 5)):
        v, bd = A.evaluate(zv, 30)
        with mpmath.workdps(50):
            err = abs(v - ref_mpc(F, zv))
        assert err <= bd * (1 + 1e-6) + mpmath.mpf(10) ** -25


def test_3f2_at_infinity_numeric():
    F = hypergeometricPFQ([rational(1, 2), rational(1, 3), rational(1, 5)], [rational(7, 4), rational(3, 2)], z)
    A = hyper_asymptotic(F, z, "infinity", terms=12)
    v, bd = A.evaluate(-12 + 5 * I, 30)
    with mpmath.workdps(40):
        r = mpmath.hyp3f2(mpmath.mpf(1) / 2, mpmath.mpf(1) / 3, mpmath.mpf(1) / 5, mpmath.mpf(7) / 4,
                          mpmath.mpf(3) / 2, mpmath.mpc(-12, 5))
        assert abs(v - r) <= bd + mpmath.mpf(10) ** -20
    assert len(A.connection_constants) == 3


def test_asymptotic_refusals():
    with pytest.raises(UnsupportedDomainError):
        hyper_asymptotic(hypergeometricU(rational(1, 3), rational(1, 2), z), z, limit=1)
    with pytest.raises(BranchRequired):
        hyper_asymptotic(hypergeometric2F1(rational(1, 3), rational(1, 5), rational(1, 7), z), z, branch="other")
    with pytest.raises(UnsupportedDomainError):
        hyper_asymptotic(hypergeometricPFQ([], [rational(1, 3), rational(1, 2)], z), z)
