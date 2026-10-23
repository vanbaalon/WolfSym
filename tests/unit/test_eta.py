"""η-functions (ETA-1): the ETA-SYN §4.1 goals, identities on all words up to a
weight, Σ inversion, expansions against numerics, multiple zeta values."""

import itertools

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb.eta import EtaAlgebra, stuffle

u = ws.symbol("u")
I = ws.I
E = EtaAlgebra(u, convention="C1")  # ETA-SYN §4.1 goals are written in C1
EQ = EtaAlgebra(u)                  # the prototype convention (QSCWeakCoupling2.m)
p = ws.parse
eta = ws.eta
mp.mp.dps = 50


def words(max_weight, first_min=1):
    out = []
    for w in range(1, max_weight + 1):
        for k in range(1, w + 1):
            for c in itertools.product(range(1, w + 1), repeat=k):
                if sum(c) == w and c[0] >= first_min:
                    out.append(c)
    return out


def num(e, digits=30):
    b = ws.evaluate(e, backend="arb", digits=digits)
    return mp.mpc(mp.mpf(str(b.real)), mp.mpf(str(b.imag)))


# ---------------------------------------------------------------- ETA-SYN §4.1 goals

def test_goal_shift21():
    assert E.canonical(p("eta(u, 2, 1) - eta(u + I, 2, 1) - eta(u + I, 2)/u")) == 0


def test_goal_deriv21():
    assert ws.diff(p("eta(u, 2, 1)"), u) == p("-2*eta(u, 3, 1) - eta(u, 2, 2)")
    assert E.diff(p("eta(u, 2, 1)")) == p("-2*eta(u, 3, 1) - eta(u, 2, 2)")


def test_goal_stuffle():
    assert E.canonical(p("eta(u, 2)*eta(u, 3)")) == p("eta(u, 2, 3) + eta(u, 3, 2) + eta(u, 5)")


def test_goal_sigma_w():
    assert E.Sigma(p("eta(u + I, 2)/u^3")) == p("eta(u, 2, 3)")


def test_goal_sigma_p():
    assert E.Sigma(p("u^2")) == p("I/3*u^3 + u^2/2 - I/6*u")


def test_goal_at_i():
    assert p("eta(I, 3, 2)") == p("I^-5*zeta(3, 2)")


def test_goal_large2():
    s = E.large_u(eta(u, 2), order=5)
    assert s.truncate() == p("-I/u + 1/(2*u^2) + I/(6*u^3) + I/(30*u^5)")


def test_goal_small2():
    s = E.small_u(eta(u, 2), order=1, even_basis="zeta")
    assert s.truncate() == p("u^-2 - zeta(2) - 2*I*zeta(3)*u")


# ---------------------------------------------------------------- identities on all words

@pytest.mark.parametrize("w", words(5))
def test_shift_relation_all_words(w):
    lhs = eta(u, *w) - eta(u + I, *w) - u ** (-w[-1]) * eta(u + I, *w[:-1])
    assert E.canonical(lhs) == 0


@pytest.mark.parametrize("w", words(4))
def test_shift_down_up_roundtrip(w):
    f = eta(u, *w) * (u + 1)
    assert E.shift(E.shift(f, 2 * I), -2 * I) == E.canonical(f)


@pytest.mark.parametrize("a,b", [((2,), (3,)), ((2, 1), (3,)), ((2, 1), (2, 2)), ((3, 1, 1), (2,))])
def test_stuffle_matches_definition_numerically(a, b):
    x = ws.rational(1, 3) + ws.rational(2, 5) * I
    lhs = num(eta(x, *a)) * num(eta(x, *b))
    rhs = sum(n * num(eta(x, *w)) for w, n in stuffle(a, b).items())
    assert abs(lhs - rhs) < mp.mpf(10) ** -25


@pytest.mark.parametrize("w", words(4))
def test_derivative_shift_commute(w):
    f = eta(u, *w)
    assert E.diff(E.shift(f, I)) == E.shift(E.diff(f), I)


# ---------------------------------------------------------------- Σ

SIGMA_INPUTS = [
    "u^3", "1/u^2", "u*eta(u, 2)", "u^3*eta(u, 3, 2)", "eta(u, 2, 1)/(u + I)^2", "u^2/(u - I)^3 + 1/(u + I/2)",
    "eta(u + I/2, 3)*u", "(u^2 + 1)*eta(u, 2, 3)", "eta(u, 2)/(u + 2*I)", "eta(u + I, 2, 2)/u^2",
    "g*u*eta(u, 3)", "eta(u - I, 2)/u",
]


@pytest.mark.parametrize("f", SIGMA_INPUTS)
def test_sigma_inverts_difference(f):
    g = ws.symbol("g")
    F = p(f)
    S = E.Sigma(F)
    assert E.canonical(S - E.shift(S, I) - F) == 0


def test_prototype_sigma_convention():
    # QSCWeakCoupling2.m: Sigma[eta[{1},{2}][u + I]/u^3] = -eta[{1,1},{2,3}][u], Sigma[c] = -I c u
    assert EQ.Sigma(p("eta(u + I, 2)/u^3")) == -eta(u, 2, 3)
    assert EQ.Sigma(p("3")) == -3 * I * u
    F = p("u^2*eta(u, 3, 1)")
    S = EQ.Sigma(F)
    assert EQ.canonical(EQ.shift(S, I) - S - F) == 0


def test_sigma_zero_mode_convention():
    S = E.Sigma(p("u + 1"))
    assert ws.substitute(S, {u: 0}) == 0  # no constant term
    assert E.Sigma(p("1/u^2")) == eta(u, 2)


def test_sigma_rejects_cross_class_products():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        E.Sigma(eta(u, 2) * eta(u + I / 2, 2))


# ---------------------------------------------------------------- canonical form

def test_shift_classes_reduce_to_base_point():
    f = E.canonical(eta(u + 3 * I / 2, 2))
    assert {s for _, fs in E.terms(f) for s, _ in fs} == {I / 2}
    assert E.canonical(eta(u + 3 * I / 2, 2) - eta(u + I / 2, 2) + 1 / (u + I / 2) ** 2) == 0


def test_cross_class_products_stay_products():
    f = E.canonical(eta(u, 2) * eta(u + I / 2, 3))
    assert E.summary(f)["terms"] == 1 and len(E.summary(f)["shift_classes"]) == 2


def test_powers_and_parameters():
    g = ws.symbol("g")
    f = E.canonical((g * eta(u, 2) + 1) ** 2)
    assert f == E.canonical(g**2 * (2 * eta(u, 2, 2) + eta(u, 4)) + 2 * g * eta(u, 2) + 1)


# ---------------------------------------------------------------- expansions against numerics

@pytest.mark.parametrize("w", [(2,), (3,), (2, 1), (3, 2), (2, 1, 1), (2, 2, 3)])
def test_large_u_against_numerics(w):
    s = E.large_u(eta(u, *w), order=14)
    x = 40 + 3 * I
    a = num(eta(x, *w), 40)
    b = num(ws.substitute(s.truncate(), {u: x}), 40)
    assert abs(a - b) < mp.mpf(10) ** -20 * max(1, abs(a))


@pytest.mark.parametrize("w", [(2,), (2, 1), (3, 2), (2, 2, 1)])
def test_small_u_against_numerics(w):
    s = E.small_u(eta(u, *w), order=6)
    x = ws.rational(1, 60) + ws.rational(1, 80) * I
    a = num(eta(x, *w), 40)
    b = num(ws.substitute(s.truncate(), {u: x}), 40)
    assert abs(a - b) < mp.mpf(10) ** -10 * max(1, abs(a))


def test_series_of_products_and_shifts():
    f = eta(u, 2) * eta(u + I / 2, 2) / (u + 1)
    s = E.large_u(f, order=8)
    x = 50 + I
    assert abs(num(ws.substitute(f, {u: x}), 40) - num(ws.substitute(s.truncate(), {u: x}), 40)) < mp.mpf(10) ** -14


def test_divergent_words_regularised():
    # eta(u, 1) = I psi(-I u) (log N dropped); leading ones via the quasi-shuffle
    x = ws.rational(1, 3) + I / 5
    x0 = mp.mpc(mp.mpf(1) / 3, mp.mpf(1) / 5)
    assert abs(num(eta(x, 1)) - 1j * mp.digamma(-1j * x0)) < mp.mpf(10) ** -25
    assert abs(num(eta(x, 1, 1)) - (num(eta(x, 1)) ** 2 - num(eta(x, 2))) / 2) < mp.mpf(10) ** -25
    s = E.large_u(eta(u, 1), order=4)
    assert s.truncate() == I * ws.log(u) + ws.pi / 2 + 1 / (2 * u) + I / (12 * u**2) + I / (120 * u**4)
    for w in [(1, 2), (1, 1, 3), (1, -2)]:
        s = E.large_u(eta(u, *w), order=12)
        xx = 30 + 2 * I
        assert abs(num(eta(xx, *w)) - num(ws.substitute(s.truncate(), {u: xx}))) < mp.mpf(10) ** -14


# ---------------------------------------------------------------- numerics and MZVs

def test_brute_force_depth_two():

    x0 = mp.mpc(mp.mpf(1) / 3, mp.mpf(1) / 5)
    s, h = 0, 0
    for n in range(20000):
        s += h * (x0 + 1j * n) ** -4
        h += (x0 + 1j * n) ** -2
    v = num(eta(ws.rational(1, 3) + I / 5, 4, 2))
    assert abs(v - s) < mp.mpf(10) ** -10


@pytest.mark.parametrize("e,v", [
    ("zeta(2, 1)", lambda: mp.zeta(3)),
    ("zeta(3, 1)", lambda: mp.pi**4 / 360),
    ("zeta(2, 2)", lambda: mp.pi**4 / 120),
    ("zeta(2, 1, 1)", lambda: mp.zeta(4)),
    ("zeta(4, 2) - zeta(3)^2 + 4*pi^6/2835", lambda: 0),
])
def test_known_mzv_values(e, v):

    assert abs(num(p(e), 45) - v()) < mp.mpf(10) ** -40


def test_zeta_syntax_roundtrip():
    z = ws.zeta(3, 2)
    assert str(z) == "zeta(3, 2)" and p("zeta(3, 2)") == z
    assert ws.to_mathematica(z) == "MZV[3, 2]" and ws.from_mathematica("MZV[3, 2]") == z
    assert ws.zeta(3) == p("zeta(3)") and eta(u) == 1
    with pytest.raises(ws.errors.ParseError):
        ws.from_mathematica("Zeta[2, x]")


# ---------------------------------------------------------------- twisted words (negative index = twist -1)

X0 = ws.rational(1, 3) + I / 5


def brute_twisted(w, M=200000):
    x0 = mp.mpc(mp.mpf(1) / 3, mp.mpf(1) / 5)
    z = [(-1 if s < 0 else 1) for s in w]
    s = [abs(t) for t in w]
    if len(w) == 1:
        return sum(z[0] ** n * (x0 + 1j * n) ** -s[0] for n in range(M))
    tot, h = 0, 0
    for n in range(M):
        tot += z[0] ** n * (x0 + 1j * n) ** -s[0] * h
        h += z[1] ** n * (x0 + 1j * n) ** -s[1]
    return tot


@pytest.mark.parametrize("w", [(-2,), (3, -2), (-3, -1)])
def test_twisted_against_brute_force(w):
    assert abs(num(eta(X0, *w)) - brute_twisted(w)) < mp.mpf(10) ** -9


@pytest.mark.parametrize("w", [c for k in (1, 2, 3) for c in itertools.product([1, 2, -1, -2], repeat=k)
                               if sum(map(abs, c)) <= 4 and c[0] != 1])
def test_twisted_shift_relation(w):
    Z = -1 if sum(1 for t in w if t < 0) % 2 else 1
    Zp = -1 if sum(1 for t in w[:-1] if t < 0) % 2 else 1
    lhs = eta(u, *w) - Z * eta(u + I, *w) - Zp * u ** (-abs(w[-1])) * eta(u + I, *w[:-1])
    assert E.canonical(lhs) == 0
    r = num(ws.substitute(lhs, {u: X0}))
    assert abs(r) < mp.mpf(10) ** -20


@pytest.mark.parametrize("a,b", [((-2,), (3,)), ((2, -1), (-2,)), ((-3, 1), (2, -2))])
def test_twisted_stuffle(a, b):
    lhs = num(eta(X0, *a)) * num(eta(X0, *b))
    rhs = sum(n * num(eta(X0, *w)) for w, n in stuffle(a, b).items())
    assert abs(lhs - rhs) < mp.mpf(10) ** -25


@pytest.mark.parametrize("f", ["eta(u, -2)/u^2", "u*eta(u, -2)", "u^2*eta(u, 3, -1)", "eta(u, -2, 1)/(u + I)^2",
                               "eta(u, 2, -2)/u", "u^3*eta(u + I/2, -3)"])
def test_twisted_sigma(f):
    for A in (E, EQ):
        S = A.Sigma(p(f))
        d = S - A.shift(S, I) if A is E else A.shift(S, I) - S
        assert A.canonical(d - p(f)) == 0


@pytest.mark.parametrize("w", [(-1,), (-2,), (3, -1), (-2, -2), (2, -1, 1)])
def test_twisted_large_u(w):
    s = E.large_u(eta(u, *w), order=16)
    x = 40 + 3 * I
    assert abs(num(eta(x, *w), 40) - num(ws.substitute(s.truncate(), {u: x}), 40)) < mp.mpf(10) ** -18


def test_twisted_values_and_syntax():
    assert p("eta(I, -1)") == I * ws.mzv(-1)
    assert abs(num(ws.mzv(-1)) + mp.log(2)) < mp.mpf(10) ** -28
    assert str(ws.mzv(-1)) == "mzv(-1)" and p("mzv(-1)") == ws.mzv(-1) and ws.zeta(-1) != ws.mzv(-1)
    assert ws.to_mathematica(ws.mzv(-1)) == "MZV[-1]" and ws.from_mathematica("MZV[-1]") == ws.mzv(-1)
    assert ws.diff(eta(u, -2, 1), u) == -2 * eta(u, -3, 1) - eta(u, -2, 2)


def test_native_element_handle():
    # audit A6: EtaElement keeps the native representation across operations
    a, b = E.element(eta(u, 2, 1)), E.element(eta(u, 3))
    p = a * b
    assert p == E.canonical(eta(u, 2, 1) * eta(u, 3))
    assert (p + 1 - p) == 1 and len(p) == 5  # stuffle: (2,1,3) (2,3,1) (3,2,1) (2,4) (5,1)
    assert (a**2).to_expr() == E.canonical(eta(u, 2, 1) ** 2)
    assert p.shift(I).to_expr() == E.shift(p.to_expr(), I)
    assert p.diff().to_expr() == E.diff(p.to_expr())
    assert E.Sigma(a * u**2).to_expr() == E.Sigma(eta(u, 2, 1) * u**2)
