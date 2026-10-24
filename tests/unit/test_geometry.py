"""Curvature from metric components."""

import pytest

import wolfsymb as ws
from wolfsymb import cos, function, sin
from wolfsymb.geometry import Metric, diag, inverse, matrix

t, r, th, ph, M, a, x, y = ws.symbols("t r th ph M a x y")


def test_schwarzschild_and_sphere():
    f = 1 - 2 * M / r
    g = Metric(diag(-f, 1 / f, r ** 2, r ** 2 * sin(th) ** 2), [t, r, th, ph])
    assert all(c == 0 for row in g.ricci() for c in row)
    assert g.kretschmann() == 48 * M ** 2 / r ** 6
    assert g.sqrt_det() == r ** 2 * sin(th)
    S = Metric(diag(a ** 2, a ** 2 * sin(th) ** 2), [th, ph])
    assert S.ricci_scalar() == 2 / a ** 2
    assert S.laplacian(cos(th)) == -2 * cos(th) / a ** 2
    assert S.christoffel()[0][1][1] == -cos(th) * sin(th)


def test_general_static_einstein_tensor_and_frw():
    A, B = function("A", 1), function("B", 1)
    G = Metric(diag(-A(r), B(r), r ** 2, r ** 2 * sin(th) ** 2), [t, r, th, ph]).einstein()
    assert ws.together(G[0][0] - A(r) * (r * ws.diff(B(r), r) + B(r) ** 2 - B(r)) / (r ** 2 * B(r) ** 2)) == 0
    sf = function("sf", 1)
    F = Metric(diag(-1, sf(t) ** 2, sf(t) ** 2, sf(t) ** 2), [t, x, y, ws.symbol("z")])
    assert F.einstein()[0][0] == 3 * ws.diff(sf(t), t) ** 2 / sf(t) ** 2


def test_inverse_and_geodesics():
    m = matrix([1, x], [x, 2])
    mi = inverse(m)
    assert all(ws.together(sum(m[i][k] * mi[k][j] for k in range(2)) - int(i == j)) == 0
               for i in range(2) for j in range(2))
    g = Metric(diag(1, r ** 2), [r, ph])            # the flat plane in polar coordinates
    s = ws.symbol("s")
    R, P = function("R", 1), function("P", 1)
    eqs = g.geodesic_equations([R(s), P(s)])
    assert eqs[0] == ws.diff(R(s), s, 2) - R(s) * ws.diff(P(s), s) ** 2


def test_inverse_with_radicals_of_symbols():
    from wolfsymb import api
    from wolfsymb.calculus import canonical
    from wolfsymb.errors import UnsupportedDomainError
    c, h = api.symbol("c"), api.symbol("h")
    r = c ** api.rational(1, 3)
    assert canonical(r ** 3 - c) == 0 and canonical((c - 1) / (r - 1)) == canonical(r ** 2 + r + 1)
    m = [[r, 1], [c, r ** 2 + h]]
    mi = inverse(m)
    assert [[canonical(sum(m[i][k] * mi[k][j] for k in range(2))) for j in range(2)] for i in range(2)] == [[1, 0], [0, 1]]
    with pytest.raises(UnsupportedDomainError):
        inverse([[r, 1], [c, r ** 2]])       # determinant c^(1/3) c^(2/3) - c = 0
