"""Exact linear systems (M4): modular, Dixon, interpolation and elimination paths."""

import random

import pytest

import wolfsymb as ws

x, y, z, g, h = ws.symbols("x y z g h")
I = ws.I


def check(eqs, sol):
    subs = dict(sol)
    for e in eqs:
        assert ws.together(ws.substitute(e, subs)) == 0


def test_small_systems():
    s = ws.solve_linear([x + y - 3, x - y - 1], [x, y])
    assert dict(s) == {x: 2, y: 1} and s.free == [] and s.rank == 2
    s = ws.solve_linear([x + I * y - 1, I * x + y], [x, y])
    assert s[x] == ws.rational(1, 2) and s[y] == -I / 2
    s = ws.solve_linear([(x + y, 1), (x - y, 2)], [x, y])  # lhs == rhs pairs
    assert s[x] == ws.rational(3, 2)


def test_underdetermined_and_inconsistent():
    s = ws.solve_linear([x + y + z - 1, 2 * x + 2 * y + 2 * z - 2], [x, y, z])
    assert s.free == [y, z] and s[x] == 1 - y - z
    s = ws.solve_linear([x + y - 1, x + y - 2], [x, y])
    assert not s.consistent and dict(s) == {}


@pytest.mark.parametrize("method", ["auto", "elimination", "interpolation"])
def test_one_parameter(method):
    eqs = [g * x + y - 1, x - g * y - h * 0 - 2]
    s = ws.solve_linear(eqs, [x, y], method=method)
    assert s[x] == (g + 2) / (g**2 + 1)
    check(eqs, s)


def test_two_parameters():
    eqs = [g * x + y - 1, x - g * y - h]
    s = ws.solve_linear(eqs, [x, y])
    assert s.method == "elimination"
    check(eqs, s)


def test_random_numeric_systems_all_methods_agree():
    rng = random.Random(7)
    for n in (5, 12, 40):
        X = ws.symbols(" ".join(f"u{i}" for i in range(n)))
        eqs = [ws.add([rng.randint(-9, 9) * X[j] for j in range(n)] + [rng.randint(-5, 5)]) for _ in range(n)]
        a = ws.solve_linear(eqs, X, method="modular")
        b = ws.solve_linear(eqs, X, method="elimination")
        assert dict(a) == dict(b)
        if n >= 30:
            c = ws.solve_linear(eqs, X)
            assert c.method == "dixon" and dict(c) == dict(a)


def test_sparse_dixon_matches_modular():
    rng = random.Random(11)
    n = 200
    X = ws.symbols(" ".join(f"v{i}" for i in range(n)))
    eqs = [ws.add([20 * X[i]] + [rng.randint(-9, 9) * X[j] for j in rng.sample(range(n), 4)] + [rng.randint(-5, 5)])
           for i in range(n)]
    s = ws.solve_linear(eqs, X)
    assert s.method == "dixon" and s.rank == n
    assert dict(s) == dict(ws.solve_linear(eqs, X, method="modular"))
    check(eqs[:20], s)


def test_sparse_singular_system_falls_back():
    n = 60
    X = ws.symbols(" ".join(f"q{i}" for i in range(n)))
    eqs = [X[i] - X[i + 1] for i in range(n - 1)] + [X[0] - X[n - 1]]  # rank n - 1
    s = ws.solve_linear(eqs, X)
    assert s.consistent and s.rank == n - 1 and len(s.free) == 1
    check(eqs, s)


def test_gaussian_sparse_system():
    rng = random.Random(3)
    n = 30
    X = ws.symbols(" ".join(f"w{i}" for i in range(n)))
    eqs = [ws.add([(rng.randint(-3, 3) + rng.randint(-3, 3) * I) * X[j] for j in rng.sample(range(n), 4)]
                  + [rng.randint(-2, 2) * I]) for _ in range(n)]
    s = ws.solve_linear(eqs, X)
    if s.consistent:
        check(eqs, s)
        assert dict(ws.solve_linear(eqs, X, method="elimination")) == dict(s)


def test_one_parameter_larger_interpolation_matches_elimination():
    rng = random.Random(11)
    n = 20
    X = ws.symbols(" ".join(f"v{i}" for i in range(n)))
    eqs = [ws.add([(rng.randint(-3, 3) + rng.randint(-2, 2) * g + rng.randint(0, 1) * g**2) * X[j]
                   for j in rng.sample(range(n), 5)] + [-(1 + g * rng.randint(0, 2))]) for _ in range(n)]
    a = ws.solve_linear(eqs, X, method="interpolation")
    b = ws.solve_linear(eqs, X, method="elimination")
    assert a.consistent == b.consistent and dict(a) == dict(b)


def test_errors():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.solve_linear([x * y - 1], [x, y])
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.solve_linear([1 / x - 1], [x])


def test_n_ary_add_and_mul():
    assert ws.add(x, y, 1) == x + y + 1
    assert ws.add([x, x, y]) == 2 * x + y
    assert ws.mul(x, y, 2) == 2 * x * y
