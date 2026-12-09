"""Feynman-integral differential equations (wolfsymb.feynman_de; C++ cpp/de)."""

from wolfsymb import api, symbols
from wolfsymb.feynman_de import epsilon_factor, gauge_transform, is_epsilon_form, is_fuchsian, singular_points, solve_canonical

x, eps = symbols("x eps")
BOX = [[-eps / x, 0, 0], [0, 0, 0], [-2 * eps / x + 2 * eps / (1 + x), 2 * eps / (1 + x), -eps / x + eps / (1 + x)]]


def test_box_structure_and_gauge():
    assert is_fuchsian(BOX, x) and is_epsilon_form(BOX, eps)
    assert len(singular_points(BOX, x)) == 3
    A = [[eps / x, 0], [-1 / x**2, eps / (x + 1)]]
    T = [[1, 0], [1 / ((1 - eps) * x), 1 / (1 - eps)]]
    B = gauge_transform(A, T, x)
    assert not is_fuchsian(A, x) and is_epsilon_form(B, eps)


def test_epsilon_factor_and_solution():
    T = [[1, eps, 0], [0, 1 + eps, 0], [1, 0, 2]]
    A = gauge_transform(BOX, T, x)
    assert not is_epsilon_form(A, eps)
    assert is_epsilon_form(gauge_transform(A, epsilon_factor(A, x, eps), x), eps)
    sol = solve_canonical([[eps / (x - 1)]], x, eps, [[1], [0], [0]], 2)
    assert api.expand(sol[0] - (1 + eps * api.mpl(x, 1) + eps**2 * api.mpl(x, 1, 1))) == 0
