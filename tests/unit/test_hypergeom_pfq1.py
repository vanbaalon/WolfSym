"""HG4: q+1Fq at and near z = 1 (Buhring/Norlund) — gate H-B09 (docs/plan-hypergeometric.md).

Certified values come from the HG3 transport (Frobenius basis at 1, connection constants of the series at 0);
the independent references are mpmath (a different algorithm: its own continuation/extrapolation) and
Buhring's continuation formula with Norlund's coefficients.
"""

import mpmath
import pytest

import wolfsymb as w
from wolfsymb import errors
from wolfsymb.hypergeom.continuation import qqi
from wolfsymb.hypergeom.mb import _cb
from wolfsymb.hypergeom import (buhring_coefficients, buhring_value_at_one, hyper_asymptotic, hyper_unit_argument,
                                pfq_near_one)

r = w.rational
I = w.I


def mp_pfq(a, b, z, dps=60):
    """mpmath reference (principal branch; on the cut z > 1 the limit from below)."""
    with mpmath.workdps(dps):
        A = [mpmath.mpf(x.numerator) / x.denominator for x in a]
        B = [mpmath.mpf(x.numerator) / x.denominator for x in b]
        q = qqi(w.number(z) if isinstance(z, int) else z)
        re = mpmath.mpf(q.re.numerator) / q.re.denominator
        im = mpmath.mpf(q.im.numerator) / q.im.denominator
        if im == 0 and re > 1:
            im = -mpmath.mpf(10) ** (-dps + 5)
        zm = mpmath.mpc(re, im)
        return mpmath.hyper(A, B, zm)


def fr(*xs):
    from fractions import Fraction
    return [Fraction(x) if not isinstance(x, tuple) else Fraction(*x) for x in xs]


# (a, b): generic s, zero-balanced, 1-balanced (Saalschutz-type), s = 2, negative s, a 4F3 and a 5F4
CORPUS = [
    (fr((1, 3), (1, 2), (1, 5)), fr((3, 2), (7, 4))),          # s = 133/60
    (fr((1, 3), (1, 2), (2, 3)), fr(1, (1, 2))),               # s = 0
    (fr((1, 3), (1, 2), (2, 3)), fr((3, 2), 1)),               # s = 1
    (fr((1, 4), (1, 2), (3, 4)), fr((5, 2), 1)),               # s = 2
    (fr((1, 3), (1, 2), (2, 3)), fr((1, 2), (1, 2))),          # s = -1/2
    (fr((1, 3), (1, 2), (1, 5), (2, 3)), fr((3, 2), (7, 4), (5, 4))),
    (fr((1, 2), (1, 3), (1, 4), (1, 5), (1, 6)), fr((3, 2), (4, 3), (5, 4), (6, 5))),
]
POINTS = [r(9, 10), r(11, 10), 1 + I / 10, r(3, 5) + I * r(4, 5), r(-1), r(2), r(1, 2) + I / 2, r(99, 100)]


def _e(xs):
    return [r(x.numerator, x.denominator) for x in xs]


def test_hb09_corpus_against_mpmath():
    """H-B09: every (function, point) of the corpus is certified and agrees with mpmath to 25 digits."""
    agree = 0
    for a, b in CORPUS:
        for z in POINTS:
            v = pfq_near_one(_e(a), _e(b), z, digits=30)
            assert v.agrees(mp_pfq(a, b, z), 25), (a, b, z, v)
            agree += 1
        s = sum(b) - sum(a)
        if s > 0:
            v1 = pfq_near_one(_e(a), _e(b), 1, digits=30)
            assert v1.agrees(mp_pfq(a, b, 1), 20)
            agree += 1
    assert agree == len(CORPUS) * len(POINTS) + sum(1 for a, b in CORPUS if sum(b) - sum(a) > 0)


def test_crosscheck_routes_and_buhring():
    a, b = CORPUS[0]
    for z in (1, r(9, 10), r(11, 10), r(3, 2)):
        pfq_near_one(_e(a), _e(b), z, digits=30, crosscheck=True)      # raises on disagreement
    a, b = CORPUS[5]
    pfq_near_one(_e(a), _e(b), 1, digits=30, crosscheck=True)
    # Buhring's generalized Gauss formula (eq. 2.16) for 3F2 at 1, and the 2F1 case (Gauss)
    v = pfq_near_one(_e(CORPUS[0][0]), _e(CORPUS[0][1]), 1, digits=30)
    assert v.agrees(buhring_value_at_one((_e(CORPUS[0][0]), _e(CORPUS[0][1]))), 18)
    g = pfq_near_one([r(1, 3), r(1, 2)], [r(9, 4)], 1, digits=30)
    G = w.gamma
    assert g.overlaps(_cb(w.evaluate(G(r(9, 4)) * G(r(17, 12)) / (G(r(23, 12)) * G(r(7, 4))), backend="arb",
                                     digits=30)))


def test_unit_argument_generic_constants():
    a, b = _e(CORPUS[0][0]), _e(CORPUS[0][1])
    U = hyper_unit_argument((a, b))
    assert U.case == "generic" and U.s == r(133, 60)
    # all three connection constants have closed forms checked against the certified balls
    assert all(v["exact"] is not None for v in U.constants.values())
    # Buhring's g_n(0) (3F2(1) closed form) times prod Gamma(b)/prod Gamma(a) are the analytic constants
    B = buhring_coefficients((a, b), nmax=2, digits=20)
    Gr = complex(w.evaluate(w.gamma(r(3, 2)) * w.gamma(r(7, 4)) /
                            (w.gamma(r(1, 3)) * w.gamma(r(1, 2)) * w.gamma(r(1, 5))), backend="arb", digits=30))
    assert U.constants["C1"]["ball"].agrees(B["g0"][0] * Gr, 15)
    assert U.constants["C2"]["ball"].agrees(B["g0"][1] * Gr, 15)
    assert U.constants["C3"]["ball"].agrees(B["gs"][0] * Gr, 15)   # g_0(s) = Gamma(-s)
    assert U.value.agrees(mp_pfq(CORPUS[0][0], CORPUS[0][1], 1), 25)


def test_unit_argument_zero_balanced_log():
    a, b = _e(CORPUS[1][0]), _e(CORPUS[1][1])
    U = hyper_unit_argument((a, b))
    assert U.case == "zero_balanced" and U.value is None
    logc = [v for v in U.constants.values() if "log^1" in v["element"]][0]
    assert logc["exact"] is not None                          # -prod Gamma(b)/prod Gamma(a)
    L = [v for v in U.constants.values() if v["element"].startswith("t^(0) log^0")][0]
    assert L["exact"] is not None                             # Ramanujan / Buhring-Srivastava (4F3 at 1)
    # behaviour: F(1 - h) + G log(h) -> L
    h = r(1, 10 ** 8)
    v = pfq_near_one(a, b, 1 - h, digits=30)
    Gv = complex(w.evaluate(-logc["exact"], backend="arb", digits=30))
    import cmath
    lim = complex(v) + Gv * cmath.log(1e-8)
    assert abs(lim - complex(L["ball"])) < 1e-6
    with pytest.raises(errors.UndefinedValueError):
        pfq_near_one(a, b, 1)


def test_unit_argument_integer_balanced():
    a, b = _e(CORPUS[2][0]), _e(CORPUS[2][1])           # s = 1
    U = hyper_unit_argument((a, b))
    assert U.case == "integer_balanced" and U.m == 1
    tlog = [v for v in U.constants.values() if v["element"].startswith("t^(1) log^1")][0]
    assert tlog["exact"] is not None                    # (-1)^(m+1)/m! prod Gamma(b)/prod Gamma(a)
    assert U.value.agrees(mp_pfq(CORPUS[2][0], CORPUS[2][1], 1), 20)
    a, b = _e(CORPUS[4][0]), _e(CORPUS[4][1])           # s = -1/2: the leading power is exact
    U = hyper_unit_argument((a, b))
    assert U.case == "generic" and U.value is None
    lead = [v for v in U.constants.values() if v["element"].startswith("t^(-1/2)")][0]
    assert lead["exact"] is not None


def test_poles_terminating_and_asymptotic_constants():
    with pytest.raises(errors.ParameterPole):
        hyper_unit_argument(([r(1, 3), r(1, 2), r(2, 3)], [r(1, 2), 0]))
    # terminating series at |z| > 1: exact polynomial value
    v = pfq_near_one([-3, r(1, 2), r(1, 3)], [r(3, 2), r(5, 4)], 3, digits=30)
    exact = w.evaluate(w.hyper_simplify(w.hypergeometricPFQ([-3, r(1, 2), r(1, 3)], [r(3, 2), r(5, 4)], 3)),
                       backend="arb", digits=30)
    assert v.overlaps(_cb(exact))
    # hyper_asymptotic at z -> 1 for 3F2 now carries Buhring's closed forms
    z = w.symbol("z")
    A = hyper_asymptotic(w.hypergeometricPFQ(_e(CORPUS[0][0]), _e(CORPUS[0][1]), z), z, limit=1, terms=4)
    assert all(v["exact"] is not None for v in A.connection_constants.values())
    val, bound = A.evaluate(r(9, 10))
    assert abs(complex(val) - complex(mp_pfq(CORPUS[0][0], CORPUS[0][1], r(9, 10)))) <= 2 * bound + 1e-25
