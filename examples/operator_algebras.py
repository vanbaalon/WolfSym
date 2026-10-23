"""Oscillators, Virasoro modes, Clifford products and shift operators."""
from wolfsymb import clifford_algebra, commutator, shift_algebra, symbol, virasoro_algebra, weyl_algebra

ad, a = weyl_algebra().gens
print("(a + ad)^4 =", (a + ad) ** 4)
V = virasoro_algebra()
L = V.L
print("[L(2), L(-2)] =", commutator(L(2), L(-2)))
print("Jacobi identity (confluence):", V.check_confluence(max_degree=3, label_range=3)["confluent"])
g0, g1, g2, g3 = clifford_algebra([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]).gens
print("(g0 + g1 + g2 + g3)^2 =", (g0 + g1 + g2 + g3) ** 2)
u = symbol("u")
S = shift_algebra("u")
baxter = S.S + S.Si - (2 * u**2 - 1) / u**2      # a Baxter-type operator
print("Baxter operator times u:", baxter * u)
