"""HG4: Mellin–Barnes representations, residue bookkeeping and divergent pFq — gate H-B12.

H-B12: MB integrals with colliding poles give correct residue sums, checked against (i) the vertical-line MB
integral by Arb's certified quadrature (estimated tails) and (ii) the heads (Arb) or the HG3 transport.
"""

import pytest

import wolfsymb as w
from wolfsymb import errors
from wolfsymb.hypergeom import (MBRepresentation, hyper_divergent, hyper_formal_series, hyper_mb_deform,
                                hyper_mb_representation, hyper_mb_residues, hyper_mb_value, pfq_near_one)
from wolfsymb.hypergeom.germ import hyper_germ
from wolfsymb.hypergeom.mb import _cb

r = w.rational
I = w.I


def ball(e, digits=30):
    return _cb(w.evaluate(e, backend="arb", digits=digits))


def test_representation_structure():
    z = w.symbol("z")
    rep = hyper_mb_representation(w.hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), z))
    assert [f.side for f in rep.pole_families()] == ["left", "left", "right"]
    lo, hi = rep.strip()
    assert abs(lo + 1 / 3) < 1e-12 and hi == 0
    P = rep.poles("left", 3)
    assert [p.order for p in P] == [2, 2, 2] and P[0].s == r(-1, 3)     # colliding families: double poles
    res = rep.residue(P[0]).value
    assert "log(-z)" in w.to_text(res)                                  # a double pole gives log X
    # a terminating parameter pinches a left pole against the right family
    rep2 = hyper_mb_representation(w.hypergeometricPFQ([-2, r(1, 2), r(1, 3)], [r(3, 2), r(5, 4)], z))
    assert rep2.pinches(5) and rep2.strip() is None
    with pytest.raises(errors.UnsupportedDomainError):
        rep2.deform(r(1, 2))


def test_hb12_double_poles_2f1():
    """2F1(a, a; c; z) at |z| > 1: double left poles; residue sum = head = MB quadrature."""
    for zz in (r(-3), r(-5, 2) + I, r(2) + 3 * I):
        F = w.hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), zz)
        v, how = hyper_mb_value(F, digits=25)
        assert "left" in how
        assert v.agrees(ball(F, 40), 22)
        q, tail = hyper_mb_representation(F).integrate(20)
        assert q.agrees(ball(F, 40), 18) and tail < 1e-20


def test_hb12_shifted_and_triple_collisions():
    """3F2 with a2 = a1 + 1 (poles collide from k = 1) and 3F2(a, a, a; ..) (triple poles) at z = -4, -2 - i."""
    cases = [([r(1, 3), r(4, 3), r(1, 5)], [r(3, 2), r(7, 4)], r(-4)),
             ([r(1, 4), r(1, 4), r(1, 4)], [r(3, 2), r(5, 3)], r(-2) - I)]
    for a, b, zz in cases:
        F = w.hypergeometricPFQ(a, b, zz)
        rep = hyper_mb_representation(F)
        orders = [p.order for p in rep.poles("left", 4)]
        assert max(orders) >= 2
        v, how = hyper_mb_value(F, digits=22)
        ref = hyper_germ((a, b), at=zz, digits=30).value           # HG3 transport
        assert v.agrees(ref, 20), (a, b, zz)
        q, tail = rep.integrate(16)
        assert q.agrees(ref, 14)


def test_barnes_first_lemma_colliding_and_deform():
    """Barnes' first lemma with a = b (double poles on the left) and c = d (double on the right)."""
    A, C = r(1, 3), r(1, 4)
    rep = MBRepresentation([(A, 1), (A, 1), (C, -1), (C, -1)], [], 1)
    G = w.gamma
    exact = ball(G(A + C) ** 4 / G(2 * A + 2 * C), 30)
    q, tail = rep.integrate(20)
    assert q.agrees(exact, 18)
    D = rep.deform(r(-5, 2))                   # crosses the double poles at -1/3, -4/3, -7/3
    assert len(D.residues) == 3 and all(rr.pole.order == 2 for _, rr in D.residues)
    v, _ = D.value(20)
    assert v.agrees(exact, 18)
    with pytest.raises(errors.UnsupportedDomainError):
        rep.deform(r(9, 4))                    # a pole on the new contour is refused
    D2 = rep.deform(2)                         # crosses the right double poles 1/4, 5/4 (weight -1)
    assert all(wt == -1 for wt, _ in D2.residues)
    v2, _ = D2.value(20)
    assert v2.agrees(exact, 18)


def test_pfq_deform_and_residue_series():
    F = w.hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), r(-3))
    D = hyper_mb_deform(F, -2)
    assert len(D.residues) == 2
    v, _ = D.value(20)
    assert v.agrees(ball(F, 30), 18)
    R = hyper_mb_residues(F, "right", 3)        # the series terms: -Res at s = k
    t = [complex(w.evaluate(x.value, backend="arb", digits=20)) for x in R]
    assert abs(t[0] + 1) < 1e-15                # -Res_{s=0} = the first series term 1


def test_white_zone_uses_transport():
    a, b = [r(1, 3), r(1, 2), r(1, 5)], [r(3, 2), r(7, 4)]
    zz = r(3, 5) + I * r(4, 5)
    F = w.hypergeometricPFQ(a, b, zz)
    rep = hyper_mb_representation(F)
    assert rep.white_zone(zz) and not rep.white_zone(r(1, 2))
    v, how = hyper_mb_value(F, digits=25)
    assert "transport" in how
    assert v.agrees(pfq_near_one(a, b, zz, digits=30), 22)


def test_divergent_requires_prescription():
    F = w.hypergeometricPFQ([r(1, 3), r(1, 2)], [], r(-1, 5))
    with pytest.raises(errors.NoCertifiedMethod):
        w.evaluate(F, backend="arb")
    with pytest.raises(errors.NoCertifiedMethod):
        hyper_divergent(F)
    mb = hyper_divergent(F, summation="mb")
    assert mb.trust == "numerically_enclosed"
    U = ball((5) ** r(1, 3) * w.hypergeometricU(r(1, 3), r(5, 6), 5), 30)     # (-1/z)^a U(a, 1 + a - b, -1/z)
    assert mb.value.agrees(U, 25)
    bo = hyper_divergent(F, summation="borel")
    assert bo.value.agrees(mb.value, 25) and bo.trust == "heuristic"


def test_divergent_3f1_and_stokes():
    F = w.hypergeometricPFQ([r(1, 3), r(1, 2), r(1, 4)], [r(5, 4)], r(-1, 5))
    mb = hyper_divergent(F, summation="mb")
    assert mb.value.agrees(hyper_divergent(F, summation="borel").value, 25)
    v, _ = hyper_mb_value(F, digits=25)
    assert v.agrees(mb.value, 22)
    # colliding a's (1/3, 4/3): exact residues with logarithms
    F2 = w.hypergeometricPFQ([r(1, 3), r(4, 3), r(1, 4)], [r(5, 4)], r(-1, 5))
    m2 = hyper_divergent(F2, summation="mb")
    assert m2.value.agrees(hyper_divergent(F2, summation="borel").value, 22)
    # the Stokes line z > 0: a side is required; the lateral sums are complex conjugates
    F3 = w.hypergeometricPFQ([r(1, 3), r(1, 2)], [], r(1, 5))
    with pytest.raises(errors.BranchRequired):
        hyper_divergent(F3, summation="mb")
    up = hyper_divergent(F3, summation="mb", direction="above").value
    dn = hyper_divergent(F3, summation="mb", direction="below").value
    assert up.conjugate().agrees(dn, 25) and abs(complex(up).imag) > 1e-3
    assert up.agrees(hyper_divergent(F3, summation="borel", direction=0.3).value, 25)
    fs = hyper_formal_series(F3)
    assert fs.coefficient(2) == r(1, 3) * r(4, 3) * r(1, 2) * r(3, 2) / 2
    assert fs.optimal_terms(r(1, 5)) > 2
