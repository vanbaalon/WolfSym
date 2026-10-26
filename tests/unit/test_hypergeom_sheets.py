"""Homotopy words for the Appell F1 arrangement and sheet decisions (wolfsymb.hypergeom.sheets; H-B14).

The complement of x y (x - 1)(y - 1)(x - y) = 0 is M_{0,5}; pi_1 = F_3 x| F_2 inside the pure braid group P_4. Loops
get exact classes (Artin action on F_4, faithful) and a combed normal form in the straight-lasso generators x1, x0,
y1, y0, yx at b* = (i/8, 1/16 + i/4)."""

from fractions import Fraction as Fr

import pytest

from wolfsymb import api
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.hypergeom import horn, multi, sheets
from wolfsymb.hypergeom.continuation import QQi

R = api.rational
BS = sheets.BASE_POINT
B = (Fr(1, 2), Fr(1, 4))


def lasso(coord, around, radius, base=BS, vertices=16, orientation="ccw"):
    return multi.multi_loop(base, coord, around, radius=radius, vertices=vertices, orientation=orientation)


def cat(*paths):
    out = list(paths[0])
    for p in paths[1:]:
        out += list(p)[1:]
    return out


def rev(p):
    return list(reversed(p))


X1, X0 = lasso(0, 1, Fr(1, 4)), lasso(0, 0, Fr(1, 32))
Y1, Y0, YX = lasso(1, 1, Fr(1, 4)), lasso(1, 0, Fr(1, 32)), lasso(1, BS[0], Fr(1, 32))


@pytest.fixture(scope="module")
def F1():
    return horn.appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))


# ---------------------------------------------------------------------------------------------- words


def test_generators_are_the_straight_lassos():
    assert [sheets.loop_class(L).text for L in (X1, X0, Y1, Y0, YX)] == ["x1", "x0", "y1", "y0", "yx"]
    assert sheets.loop_class(lasso(0, 1, Fr(1, 4), orientation="cw")).text == "x1^-1"
    for L in (X0, Y0, YX):
        assert sheets.loop_class(L).local          # loops near the origin: the local group N
    assert not sheets.loop_class(X1).local and not sheets.loop_class(Y1).local


def test_words_follow_the_path_order_and_the_semidirect_product():
    assert sheets.loop_class(cat(Y0, Y1, YX)).text == "y0*y1*yx"
    assert sheets.loop_class(cat(X0, X1)).text == "x0*x1"
    assert sheets.loop_class(cat(X1, X0)).text == "x1*x0"
    assert sheets.loop_class(cat(Y1, X1)).text == "y1 . x1"
    c = sheets.loop_class(cat(X1, Y1))                  # x1 y1 = (x1 y1 x1^-1) x1: the action of F_2 on F_3
    assert c.base_text == "x1" and c.fiber_text != "y1"
    assert sheets.loop_class(cat(X1, X1)).text == "x1^2"


def test_homotopic_polygons_have_equal_classes():
    a = sheets.loop_class(lasso(0, 1, Fr(1, 4), vertices=16))
    b = sheets.loop_class(lasso(0, 1, Fr(1, 3), vertices=8))
    c = sheets.loop_class(lasso(0, 1, Fr(1, 4), vertices=5))
    assert a == b == c
    # a loop at another base point is conjugated to b* by the canonical connector; homotopic loops still agree
    assert sheets.loop_class(lasso(0, 1, None, base=B)) == sheets.loop_class(lasso(0, 1, Fr(1, 3), base=B))
    # a null-homotopic detour (out and back along the same polygon) is trivial
    assert sheets.loop_class(cat(X1, rev(X1))).trivial


def test_commutators_abelian_winding_zero_but_not_homotopic():
    comm = cat(X1, Y1, rev(X1), rev(Y1))
    c = sheets.loop_class(comm)
    assert not c.trivial and not c.local
    assert c.text == "y1^-1*yx^-1*y1*yx"
    loc = sheets.loop_class(cat(X0, Y0, rev(X0), rev(Y0)))
    assert not loc.trivial and loc.local
    # y going around a circle that encloses x's whole motion commutes with it (disjoint supports)
    big = lasso(1, 1, Fr(3, 4), base=B)
    small = lasso(0, 1, Fr(1, 4), base=B)
    assert sheets.loop_class(cat(small, big, rev(small), rev(big))).trivial


def test_paths_through_the_locus_are_refused():
    with pytest.raises(UnsupportedDomainError):
        sheets.braid_word([B, (Fr(3, 2), Fr(1, 4))])               # through x = 1
    with pytest.raises(UnsupportedDomainError):
        sheets.braid_word([(Fr(1, 8), Fr(1, 4)), (Fr(1, 2), Fr(1, 4))])   # through x = y
    with pytest.raises(UnsupportedDomainError):
        sheets.braid_word([(QQi(1, 1), Fr(1, 4)), (QQi(1, -1), Fr(1, 4))])  # vertical segment through x = 1


# ---------------------------------------------------------------------------------------------- germs and sheets


def test_germ_classes_and_same_sheet(F1):
    above = multi.multi_continue(F1, [B, ((1, Fr(1, 2)), Fr(1, 4)), (Fr(3, 2), Fr(1, 4))], digits=30)
    above2 = multi.multi_continue(F1, [B, ((Fr(1, 2), 1), Fr(1, 4)), ((Fr(3, 2), 1), Fr(1, 4)),
                                       (Fr(3, 2), Fr(1, 4))], digits=30)
    below = multi.multi_continue(F1, [B, ((1, Fr(-1, 2)), Fr(1, 4)), (Fr(3, 2), Fr(1, 4))], digits=30)
    # the principal value on the cut x > 1 is the limit from below: "below" is principal, "above" one loop off
    assert below.path_class().trivial
    assert above.path_class().text == "x1^-1" and above2.path_class() == above.path_class()
    d = above.same_sheet(above2)
    assert d.verdict == "same" and d.homotopic and bool(d)
    d = above.same_sheet(below)
    assert d.verdict == "different" and d.homotopic is False
    assert multi.multi_germ(F1, (Fr(-2), Fr(-3, 2)), digits=20).path_class().trivial
    m = multi.multi_monodromy(F1, lasso(0, 1, None, base=B), digits=20)
    assert m.word is not None and m.word.text == "x1"


def test_loop_around_x_equals_y_near_the_origin_fixes_f_not_the_system(F1):
    p = (Fr(1, 4), Fr(1, 8))
    g0 = multi.multi_germ(F1, p, digits=25)
    loop = lasso(1, Fr(1, 4), Fr(1, 16), base=p)
    g1 = multi.multi_continue(g0, loop, digits=25)
    d = g1.same_sheet(g0)
    assert d.verdict == "same" and not d.loop.trivial and d.loop.local
    assert g1.value.overlaps(g0.value)
    # the whole solution space does change: the monodromy around x = y is a pseudo-reflection
    s = sheets.same_continuation(F1, loop, [p], digits=25)
    assert s.verdict == "different"


def test_same_continuation_commutator_is_certified_nontrivial(F1):
    Bc = (Fr(1, 2), QQi(0, Fr(1, 4)))
    a, b = lasso(0, 1, Fr(1, 4), base=Bc), lasso(1, 1, Fr(1, 4), base=Bc)
    comm = cat(a, b, rev(a), rev(b))
    w = multi.multi_monodromy(F1, comm, digits=20)
    assert all(abs(v) < 1e-9 for v in w.winding.values())       # abelian label: trivial
    assert not w.word.trivial                                    # homotopy word: not
    d = sheets.same_continuation(F1, comm, [Bc], digits=20)
    assert d.verdict == "different" and d.homotopic is False
    d2 = sheets.same_continuation(F1, lasso(0, 1, Fr(1, 4), base=B), lasso(0, 1, Fr(1, 3), base=B, vertices=8),
                                  digits=20)
    assert d2.verdict == "same" and d2.homotopic


def test_finite_monodromy_is_undecided_not_same():
    # c - a - b1 = 1/2: the loop around x = 1 is a reflection of order 2, so twice around is the identity matrix,
    # but the paths are not homotopic: the engine says "undecided", never "same"
    H = horn.appell_f1(R(1, 8), R(1, 8), R(2, 7), R(3, 4))
    one = lasso(0, 1, Fr(1, 4), base=B)
    two = cat(one, one)
    assert sheets.same_continuation(H, one, [B], digits=20).verdict == "different"
    d = sheets.same_continuation(H, two, [B], digits=20)
    assert d.verdict == "undecided" and d.homotopic is False and d.loop.text.endswith("^2")


def test_other_arrangements_have_no_word():
    H = horn.appell_f2(R(6, 5), R(7, 6), R(3, 2), R(-1, 2), R(-2, 7))
    g = multi.multi_germ(H, (Fr(1, 8), Fr(1, 8)), digits=15)
    with pytest.raises(UnsupportedDomainError):
        g.path_class()
    assert g.same_sheet(g).verdict == "undecided"      # no word: only the numerical comparison
