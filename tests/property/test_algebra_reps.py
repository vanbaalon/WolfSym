"""Algebras checked against faithful-enough representations.

Random elements are multiplied in the algebra; the product must act on test
objects exactly as the composition of the factors' actions. This tests the
rewrite rules, the exchange templates, Ore commutation and the normal-form
bookkeeping independently of how they are implemented.
"""

from hypothesis import given, settings
from hypothesis import strategies as st

import wolfsymb as ws

settings.register_profile("ci", max_examples=300, deadline=None, derandomize=True)
settings.load_profile("ci")

x, u, t, q, hbar = ws.symbols("x u t q hbar")


def act(element, ops, f):
    """Apply an algebra element to f: words act right to left."""
    total = 0
    for word, coeff in element.terms():
        g = f
        for atom in reversed(word):
            g = ops[atom](g)
        total = total + coeff * g
    return total


def elements(algebra, gens, max_terms=3, max_len=3, coeffs=st.integers(-3, 3)):
    word = st.lists(st.sampled_from(gens), min_size=0, max_size=max_len)
    term = st.tuples(coeffs, word)

    def build(terms):
        e = algebra.zero()
        for c, w in terms:
            p = algebra.one()
            for g in w:
                p = p * g
            e = e + c * p
        return e

    return st.lists(term, min_size=1, max_size=max_terms).map(build)


# --------------------------------------------------------------------- Weyl: ad -> x*, a -> hbar d/dx

W = ws.weyl_algebra(hbar=hbar)
AD, A = W.gens
WEYL_OPS = {ws.symbol("ad"): lambda f: x * f, ws.symbol("a"): lambda f: hbar * ws.diff(f, x)}
TEST_F = x**4 + 3 * x**2 - x + 7


@given(elements(W, [AD, A]), elements(W, [AD, A]))
def test_weyl_representation(p, r):
    lhs = act(p * r, WEYL_OPS, TEST_F)
    rhs = act(p, WEYL_OPS, act(r, WEYL_OPS, TEST_F))
    assert ws.expand(lhs - rhs) == 0


# --------------------------------------------------------------------- Witt (Virasoro with c = 0): L(m) -> -x^(m+1) d/dx

V = ws.virasoro_algebra(c=0)
LS = [V.L(m) for m in range(-2, 3)]


def witt_ops():
    ops = {}
    for m in range(-6, 7):
        atom = V.L(m).terms()[0][0][0]
        ops[atom] = (lambda m: lambda f: -x ** (m + 1) * ws.diff(f, x))(m)
    return ops


WITT = witt_ops()
WITT_F = x**3 + 2 / x + 5


@given(elements(V, LS, max_len=2), elements(V, LS, max_len=2))
def test_witt_representation(p, r):
    lhs = act(p * r, WITT, WITT_F)
    rhs = act(p, WITT, act(r, WITT, WITT_F))
    assert ws.together(lhs - rhs) == 0


# --------------------------------------------------------------------- matrices: su(2) and Clifford


def mat_ops(mats):
    def apply(m):
        return lambda v: [sum(m[i][j] * v[j] for j in range(len(v))) for i in range(len(v))]

    return {k: apply(m) for k, m in mats.items()}


def act_vec(element, ops, v):
    total = [0] * len(v)
    for word, coeff in element.terms():
        g = v
        for atom in reversed(word):
            g = ops[atom](g)
        total = [a + coeff * b for a, b in zip(total, g)]
    return total


SU2 = ws.lie_algebra(["e", "f", "h"], {("e", "f"): "h", ("h", "e"): "2*e", ("h", "f"): "-2*f"})
E, Fg, H = SU2.gens
# The spin-1 representation.
SPIN1 = mat_ops({
    ws.symbol("e"): [[0, 2, 0], [0, 0, 1], [0, 0, 0]],
    ws.symbol("f"): [[0, 0, 0], [1, 0, 0], [0, 2, 0]],
    ws.symbol("h"): [[2, 0, 0], [0, 0, 0], [0, 0, -2]],
})

CL = ws.clifford_algebra([[1, 0, 0], [0, -1, 0], [0, 0, -1]])
G0, G1, G2 = CL.gens
I = ws.I
# 2x2 gamma matrices for signature (+, -, -): g0 = sigma_x, g1 = i sigma_y, g2 = i sigma_z.
GAMMA = mat_ops({
    ws.symbol("g0"): [[0, 1], [1, 0]],
    ws.symbol("g1"): [[0, 1], [-1, 0]],
    ws.symbol("g2"): [[I, 0], [0, -I]],
})


@given(elements(SU2, [E, Fg, H]), elements(SU2, [E, Fg, H]))
def test_su2_spin1_representation(p, r):
    v = [ws.number(1), ws.number(-2), ws.number(5)]
    lhs = act_vec(p * r, SPIN1, v)
    rhs = act_vec(p, SPIN1, act_vec(r, SPIN1, v))
    assert all(ws.expand(a - b) == 0 for a, b in zip(lhs, rhs))


@given(elements(CL, [G0, G1, G2]), elements(CL, [G0, G1, G2]))
def test_clifford_gamma_representation(p, r):
    v = [ws.number(3), ws.number(-1)]
    lhs = act_vec(p * r, GAMMA, v)
    rhs = act_vec(p, GAMMA, act_vec(r, GAMMA, v))
    assert all(ws.expand(a - b) == 0 for a, b in zip(lhs, rhs))


# --------------------------------------------------------------------- q-plane: x -> t*, y -> f(t/q)

Q = ws.q_commuting_algebra("x y")
QX, QY = Q.gens
Q_OPS = {ws.symbol("x"): lambda f: t * f, ws.symbol("y"): lambda f: ws.substitute(f, {t: t / q})}
Q_F = t**3 - 2 * t + 1


@given(elements(Q, [QX, QY]), elements(Q, [QX, QY]))
def test_q_plane_representation(p, r):
    lhs = act(p * r, Q_OPS, Q_F)
    rhs = act(p, Q_OPS, act(r, Q_OPS, Q_F))
    assert ws.together(lhs - rhs) == 0


# --------------------------------------------------------------------- Ore: shift operators with coefficients in u

SH = ws.shift_algebra("u")
SI, S = SH.gens
SHIFT_OPS = {ws.symbol("S"): lambda f: ws.substitute(f, {u: u + I}),
             ws.symbol("Si"): lambda f: ws.substitute(f, {u: u - I})}
SHIFT_F = 1 / (u**2 + 1) + u


def shift_elements():
    coeffs = st.sampled_from([ws.number(1), u, 1 / u, u**2 - 1, ws.number(-2)])
    return elements(SH, [S, SI, SH(u)], max_terms=2, max_len=3, coeffs=coeffs)


def act_coeff(element, f):
    # A coefficient c (on the left) multiplies; "u" generators are not used here.
    total = 0
    for word, coeff in element.terms():
        g = f
        for atom in reversed(word):
            g = SHIFT_OPS[atom](g)
        total = total + coeff * g
    return total


@given(shift_elements(), shift_elements())
@settings(max_examples=100)
def test_shift_representation(p, r):
    lhs = act_coeff(p * r, SHIFT_F)
    rhs = act_coeff(p, act_coeff(r, SHIFT_F))
    assert ws.together(lhs - rhs) == 0
