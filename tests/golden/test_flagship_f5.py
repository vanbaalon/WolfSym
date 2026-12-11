"""Flagship F5 (PLAN-V4 §2.6): Weyl algebra, Ore operators and Koszul signs against closed forms.

Each identity is a classical normal-ordering or commutation formula; the algebra's normal form must equal the closed
form exactly. Sources: the Weyl/oscillator identities and Wick's theorem for (a + a†)^n (e.g. Blasiak, Horzela,
Penson, Solomon, Duchamp, "Combinatorics and Boson normal ordering", Am. J. Phys. 75 (2007)); the Leibniz rule for
D^n x^m in the Weyl algebra A_1 (Coutinho, "A Primer of Algebraic D-modules", 1995, ch. 1); shift operators
(Ore 1933; Chyzak-Salvy 1998); Koszul sign rule for Grassmann/Clifford products; the Gaussian binomial theorem in
the quantum plane (Kassel, "Quantum Groups", IV.2); sl2 and Virasoro brackets (Kac-Raina, "Bombay Lectures").
"""

from math import comb, factorial

import pytest

from wolfsymb import api
from wolfsymb.algebra import (clifford_algebra, differential_algebra, grassmann_algebra, lie_algebra,
                              q_commuting_algebra, shift_algebra, virasoro_algebra, weyl_algebra)


def dfact(n: int) -> int:
    return 1 if n <= 0 else n * dfact(n - 2)


# ---------------------------------------------------------------- Weyl algebra, [a, a†] = 1

@pytest.mark.parametrize("n", range(1, 13))
def test_weyl_annihilator_past_creator(n):
    W = weyl_algebra()
    a, ad = W.a, W.ad
    assert a ** n * ad == ad * a ** n + n * a ** (n - 1)
    assert a * ad ** n == ad ** n * a + n * ad ** (n - 1)


@pytest.mark.parametrize("k", range(1, 8))
def test_number_operator_grades(k):
    W = weyl_algebra()
    a, ad = W.a, W.ad
    N = ad * a
    assert N * ad ** k - ad ** k * N == k * ad ** k
    assert N * a ** k - a ** k * N == -k * a ** k


@pytest.mark.parametrize("n", range(1, 9))
def test_wick_normal_ordering_of_x_power(n):
    """(a + a†)^n = Σ_k C(n, 2k) (2k − 1)!! :(a + a†)^(n − 2k):, with :ad^j a^m: in normal order."""
    W = weyl_algebra()
    a, ad = W.a, W.ad
    expected = W(0)
    for k in range(0, n // 2 + 1):
        m = n - 2 * k
        normal = W(0)
        for j in range(m + 1):
            normal = normal + comb(m, j) * ad ** j * a ** (m - j)
        expected = expected + comb(n, 2 * k) * dfact(2 * k - 1) * normal
    assert (a + ad) ** n == expected


def test_weyl_modes_are_independent():
    W = weyl_algebra(modes=True)
    a1, a2, ad1, ad2 = W.a(1), W.a(2), W.ad(1), W.ad(2)
    assert a1 * ad1 - ad1 * a1 == W(1)
    assert a1 * ad2 - ad2 * a1 == W(0)
    assert (a1 * ad1) * (a2 * ad2) == (a2 * ad2) * (a1 * ad1)


# ---------------------------------------------------------------- Ore operators

@pytest.mark.parametrize("n,m", [(1, 1), (2, 3), (3, 4), (4, 2), (5, 5), (6, 3)])
def test_leibniz_rule_for_derivations(n, m):
    """D^n x^m = Σ_k C(n, k) m!/(m − k)! x^(m − k) D^(n − k)."""
    A = differential_algebra("x")
    x = api.symbol("x")
    expected = A(0)
    for k in range(0, min(n, m) + 1):
        expected = expected + A(comb(n, k) * factorial(m) // factorial(m - k) * x ** (m - k)) * A.D ** (n - k)
    assert A.D ** n * A(x ** m) == expected


@pytest.mark.parametrize("n", range(1, 8))
def test_shift_operator(n):
    """S f(u) = f(u + 1) S: S^n u^2 = (u + n)^2 S^n, and S^n (1/u) = 1/(u + n) S^n."""
    S = shift_algebra("u", 1, inverse=False)
    u = api.symbol("u")
    assert S.S ** n * S(u ** 2) == S((u + n) ** 2) * S.S ** n
    assert S.S ** n * S(1 / u) == S(1 / (u + n)) * S.S ** n


def test_shift_with_inverse_and_difference_operator():
    S = shift_algebra("u", 1, inverse=True)
    u = api.symbol("u")
    Sinv = next(g for g in S.gens if g != S.S)
    assert S.S * Sinv == S(1) and Sinv * S.S == S(1)
    delta = S.S - S(1)                        # the forward difference: Δ u^2 = (u + 1)^2 S − u^2
    assert delta * S(u ** 2) == S((u + 1) ** 2) * S.S - S(u ** 2)


# ---------------------------------------------------------------- Koszul signs

def test_grassmann_signs():
    G = grassmann_algebra(["t1", "t2", "t3", "t4"])
    t1, t2, t3, t4 = G.t1, G.t2, G.t3, G.t4
    assert t2 * t1 == -(t1 * t2)
    assert t1 * t1 == G(0) and (t1 + t2) ** 2 == G(0)
    assert (t1 * t2) * (t3 * t4) == (t3 * t4) * (t1 * t2)          # even elements commute
    assert (t1 * t2) * t3 == t3 * (t1 * t2)                        # even with odd: commute
    assert t3 * t2 * t1 == -(t1 * t2 * t3)                         # the reversal of three: sign (-1)^3
    assert t4 * t3 * t2 * t1 == t1 * t2 * t3 * t4                   # of four: (-1)^6
    assert (G(1) + t1 * t2) * (G(1) - t1 * t2) == G(1)             # (t1 t2)^2 = 0
    s = t1 + t2 + t3
    assert s * s == G(0)


def test_clifford_squares():
    C = clifford_algebra([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    e1, e2, e3 = C.g0, C.g1, C.g2
    assert e1 * e1 == C(1) and e2 * e1 == -(e1 * e2)
    assert (e1 * e2) ** 2 == C(-1)                                 # a bivector squares to −1
    assert (e1 * e2 * e3) ** 2 == C(-1)                            # the pseudoscalar in 3D Euclidean space
    v = C(api.symbol("p")) * e1 + C(api.symbol("q")) * e2
    assert v * v == C(api.symbol("p") ** 2 + api.symbol("q") ** 2)
    M = clifford_algebra([[1, 0], [0, -1]])                        # signature (+, −)
    assert M.g1 * M.g1 == M(-1) and (M.g0 * M.g1) ** 2 == M(1)


@pytest.mark.parametrize("n", range(1, 7))
def test_quantum_plane_binomial(n):
    """x y = q y x: (x + y)^n = Σ_k [n k]_{1/q} x^k y^(n−k) with x before y (Gaussian binomials in 1/q)."""
    Q = q_commuting_algebra(["x", "y"])
    x, y = Q.x, Q.y
    p = api.symbol("q") ** -1

    def qint(k):
        return sum((p ** i for i in range(k)), api.number(0))

    def qfact(k):
        r = api.number(1)
        for i in range(1, k + 1):
            r = r * qint(i)
        return r

    expected = Q(0)
    for k in range(n + 1):
        c = api.together(qfact(n) / (qfact(k) * qfact(n - k)))
        expected = expected + Q(c) * x ** k * y ** (n - k)
    assert (x + y) ** n == expected


# ---------------------------------------------------------------- Lie algebras

def test_sl2_casimir_and_powers():
    L = lie_algebra(["e", "f", "h"], {("e", "f"): "h", ("h", "e"): "2*e", ("h", "f"): "-2*f"})
    e, f, h = L.e, L.f, L.h
    C = e * f + f * e + h * h * L(api.rational(1, 2))
    for g in (e, f, h):
        assert C * g == g * C
    for n in range(1, 6):     # e f^n = f^n e + n f^(n−1) (h − n + 1)
        assert e * f ** n == f ** n * e + n * f ** (n - 1) * (h - L(n - 1))


def test_virasoro_brackets_and_jacobi():
    V = virasoro_algebra()
    L = V.L
    c = api.symbol("c")

    def br(x, y):
        return x * y - y * x

    assert br(L(2), L(-2)) == 4 * L(0) + V(c / 2)
    assert br(L(1), L(-1)) == 2 * L(0)
    assert br(L(3), L(-3)) == 6 * L(0) + V(2 * c)
    for (m, n, k) in [(1, 2, -3), (2, -1, -1), (3, -2, -1), (1, 1, -2)]:
        jac = br(L(m), br(L(n), L(k))) + br(L(n), br(L(k), L(m))) + br(L(k), br(L(m), L(n)))
        assert jac == V(0)
