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


def test_lee_algorithm():
    from wolfsymb.feynman_de import epsilon_form, fuchsify, normalize
    A = [[eps / x, 0], [-1 / x**2, eps / (x + 1)]]
    F, T = fuchsify(A, x)
    assert is_fuchsian(F, x)
    G = gauge_transform(BOX, [[x, 0, 0], [1 / (x + 1)**2, 1, 0], [0, 1 / x**2, 1 / (x - 3)]], x)
    S, T = epsilon_form(G, x, eps)
    assert is_epsilon_form(S, eps) and is_fuchsian(S, x)
    N, _ = normalize([[(1 + eps) / x - (1 + eps) / (x - 1)]], x, eps)
    assert api.expand(api.together(N[0][0] - (eps / x - eps / (x - 1)))) == 0


def test_block_triangular():
    from wolfsymb.feynman_de import block_triangular
    P, sizes = block_triangular(BOX)
    assert sizes == [1, 1, 1]


def test_transport():
    from wolfsymb.feynman_de import transport
    T = transport([[0, 0], [1 / x, 0]], x, [1, 3], digits=20)
    assert abs(complex(T[1][0]) - 1.0986122886681098) < 1e-14
    # x^eps at eps = 1/3 around the origin through the upper half plane
    U = transport([[eps / x]], x, [1, api.parse("I"), -1], digits=20, values={eps: api.parse("1/3")})
    assert abs(complex(U[0][0]) - complex(0.5, 0.8660254037844386)) < 1e-14
