"""Intersection numbers (wolfsymb.intersection; C++ cpp/intersection)."""

from wolfsymb import api, symbols
from wolfsymb.intersection import count_masters, decompose, intersection_matrix, intersection_number, twisted_dlog

z, a, b, D, s, r = symbols("z a b D s r")


def same(x, y):
    return api.together(x - y) == 0


def test_beta_twist():
    w = twisted_dlog(z**a * (z - 1)**b, z)
    assert same(intersection_number(w, 1 / z, 1 / z, z), b / (a * (a + b)))
    assert same(intersection_number(w, 1 / z**2, 1 / z, z), b / (a * (a - 1)))
    assert same(decompose(w, 1 / z**2, [1 / z], [1 / z], z)[0], (a + b) / (a - 1))
    assert count_masters(w, z) == 1


def test_mastrolia_mizera_matrix():
    w = (D - 5) * z * (2 * z**2 - s**2 - r**2) / ((z**2 - s**2) * (z**2 - r**2))
    phi = [1 / (z + r) - 1 / (z + s), 1 / (z + s) - 1 / (z - s), 1 / (z - s) - 1 / (z - r)]
    C = intersection_matrix(w, phi, phi, z)
    assert same(C[0][0], 4 / (D - 5)) and same(C[0][1], -2 / (D - 5)) and same(C[0][2], 0 * D)
    assert count_masters(w, z) == 3


def test_two_variables_by_fibration():
    from wolfsymb import symbols
    from wolfsymb.intersection import intersection_number_2
    z1, z2, a, b, c, d = symbols("z1 z2 a b c d")
    u = z1**a * (1 - z1)**b * z2**c * (1 - z2)**d
    r = intersection_number_2(u, 1 / (z1 * z2), 1 / (z1 * z2), z1, z2, [1 / z2], [1 / z2])
    from wolfsymb import api
    assert api.simplify(r - b * d / (a * c * (a + b) * (c + d))) == 0
