"""IBP reduction (wolfsymb.ibp; C++ cpp/ibp): one-loop closed forms, zero sectors, symmetries."""

from wolfsymb import api, symbol, symbols
from wolfsymb.ibp import Family

d = symbol("d")


def same(a, b):
    return api.simplify(a - b) == 0


def test_bubble_and_tadpole():
    k, p = symbols("k p")
    r = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3}).reduce([(1, 2), (2, 2), (0, 3)])
    assert r.masters == [(1, 1)]
    assert same(r.rule((1, 2))[(1, 1)], -(d - 3) / 3)
    assert same(r.rule((2, 2))[(1, 1)], (d - 3) * (d - 6) / 9)
    assert r.rule((0, 3)) == {}  # scaleless
    t = Family([k], [], [k**2 - 2]).reduce([(3,)])
    assert same(t.rule((3,))[(1,)], (d - 2) * (d - 4) / 32)


def test_triangle_and_sunrise_symmetry():
    k, p1, p2 = symbols("k p1 p2")
    tri = Family([k], [p1, p2], [k**2, (k + p1)**2, (k + p1 + p2)**2], {(p1, p1): 0, (p2, p2): 0, (p1, p2): api.rational(5, 2)})
    r = tri.reduce([(1, 1, 1)])
    assert r.masters == [(1, 0, 1)]
    assert same(r.rule((1, 1, 1))[(1, 0, 1)], -2 * (d - 3) / (5 * (d - 4)))
    assert tri.sector_is_zero((1, 1, 0)) and not tri.sector_is_zero((1, 0, 1))
    k1, k2, p = symbols("k1 k2 p")
    sun = Family([k1, k2], [p], [k1**2 - 1, k2**2 - 1, (k1 + k2 + p)**2 - 1, (k1 + p)**2, (k2 + p)**2], {(p, p): 3})
    r = sun.reduce([(1, 1, 1, 0, 0), (2, 1, 1, 0, 0), (1, 2, 1, 0, 0), (1, 1, 1, -1, 0)])
    assert sum(1 for m in r.masters if min(m[:3]) > 0) == 2
    assert sum(1 for m in r.masters if min(m[:3]) <= 0) == 1
    assert r.stats["symmetry_relations"] > 0


def test_symbolic_kinematics():
    k, p1, p2, p3 = symbols("k p1 p2 p3")
    s, t = symbols("s t")
    box = Family([k], [p1, p2, p3], [k**2, (k + p1)**2, (k + p1 + p2)**2, (k + p1 + p2 + p3)**2],
                 {(p1, p1): 0, (p2, p2): 0, (p3, p3): 0, (p1, p2): s / 2, (p2, p3): t / 2, (p1, p3): -(s + t) / 2})
    r = box.reduce([(1, 1, 1, 2)])
    assert same(r.rule((1, 1, 1, 2))[(1, 1, 1, 1)], -(d - 5) / t)


def test_syzygy_seeding_matches_laporta():
    k, p1, p2 = symbols("k p1 p2")
    tri = Family([k], [p1, p2], [k**2, (k + p1)**2, (k + p1 + p2)**2], {(p1, p1): 0, (p2, p2): 0, (p1, p2): api.rational(5, 2)})
    r0 = tri.reduce([(1, 1, 1), (1, 1, 0)])
    r1 = tri.reduce([(1, 1, 1), (1, 1, 0)], syzygy_degree=2, laporta=False)
    assert r1.masters == r0.masters and r1.stats["syzygy_relations"] > 0
    assert same(r1.rule((1, 1, 1))[(1, 0, 1)], r0.rule((1, 1, 1))[(1, 0, 1)])
