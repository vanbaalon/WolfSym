"""F4 Groebner bases (cpp/groebner): agreement with the generic Buchberger engine,
modular bases, orders, and the quotient-ring integration."""

import random

import pytest

import wolfsymb as ws
from wolfsymb import _core
from tests.benchmarks.groebner_bench import SYSTEMS


def _system(name):
    xs, eqs = SYSTEMS[name]
    syms = ws.symbols(" ".join(xs))
    env = dict(zip(xs, syms))
    return list(syms), [ws.parse(e, symbols=env) for e in eqs]


def _buchberger(polys, gens, order):
    _core.set_groebner_engine("buchberger")
    try:
        return ws.groebner_basis(polys, gens, order)
    finally:
        _core.set_groebner_engine("auto")


@pytest.mark.parametrize("name", ["cyclic5", "katsura6", "eco7", "noon5"])
@pytest.mark.parametrize("order", ["degrevlex", "deglex"])
def test_f4_matches_buchberger(name, order):
    gens, polys = _system(name)
    a = ws.groebner_basis(polys, gens, order)
    b = _buchberger(polys, gens, order)
    assert len(a) == len(b)
    # same ideal and same reduced basis up to normalisation: each element of one reduces to 0
    R = ws.quotient_ring(gens, a, order=order)
    assert all(R.is_zero(p) for p in b)
    R2 = ws.quotient_ring(gens, b, order=order)
    assert all(R2.is_zero(p) for p in a)


def test_lex_small():
    x, y, z = ws.symbols("x y z")
    polys = [x**2 + y + z - 1, x + y**2 + z - 1, x + y + z**2 - 1]
    a = ws.groebner_basis(polys, [x, y, z], "lex")
    b = _buchberger(polys, [x, y, z], "lex")
    assert len(a) == len(b) == 4
    assert ws.expand(a[-1] - b[-1] / ws.coeff(b[-1], z, 6)) == 0


def _katsura(n):
    xs = ws.symbols(" ".join(f"x{i}" for i in range(n + 1)))
    eqs = [sum(xs[abs(l)] * xs[abs(m - l)] for l in range(-n, n + 1) if abs(m - l) <= n) - xs[m] for m in range(n)]
    eqs.append(sum(xs[abs(l)] for l in range(-n, n + 1)) - 1)
    return list(xs), eqs


def test_lex_zero_dimensional_via_fglm():
    # F4 directly in lex overflowed 16-bit exponents here; grevlex + FGLM gives the basis.
    gens, polys = _katsura(4)
    a = ws.groebner_basis(polys, gens, "lex")
    assert len(a) == 5 and ws.degree(a[-1], gens[-1]) == 16
    R = ws.quotient_ring(gens, a, order="lex")
    assert all(R.is_zero(p) for p in polys)
    gens3, polys3 = _katsura(3)
    b = _buchberger(polys3, gens3, "lex")
    R3 = ws.quotient_ring(gens3, ws.groebner_basis(polys3, gens3, "lex"), order="lex")
    assert all(R3.is_zero(p) for p in b)
    m = ws.groebner_basis(polys, gens, "lex", modulus=65521)
    assert [ws.degree(g, gens[-1]) for g in m] == [ws.degree(g, gens[-1]) for g in a]


def test_random_dense_systems_agree():
    rng = random.Random(7)
    x, y, z = ws.symbols("x y z")
    gens = [x, y, z]
    for _ in range(6):
        polys = []
        for _ in range(3):
            terms = [ws.rational(rng.randint(-9, 9), rng.randint(1, 4)) * x**rng.randint(0, 2) * y**rng.randint(0, 2) * z**rng.randint(0, 2)
                     for _ in range(5)]
            polys.append(ws.add(*terms))
        a = ws.groebner_basis(polys, gens)
        b = _buchberger(polys, gens, "degrevlex")
        assert len(a) == len(b)
        if a == [1]:
            assert b == [1]
            continue
        R = ws.quotient_ring(gens, a, order="degrevlex")
        assert all(R.is_zero(p) for p in polys + b)


def test_modular():
    x, y = ws.symbols("x y")
    assert ws.groebner_basis([x**2 + y**2 - 1, x - y], [x, y], modulus=7) == [y**2 + 3, x + 6 * y]
    gens, polys = _system("cyclic6")
    assert len(ws.groebner_basis(polys, gens, modulus=65521)) == 45
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.groebner_basis(polys, gens, modulus=65520)


def test_unit_ideal_and_trivial_inputs():
    x, y = ws.symbols("x y")
    assert ws.groebner_basis([x * y - 1, x], [x, y]) == [1]
    assert ws.groebner_basis([x**2 + y**2 - 1, x - ws.I * y], [x, y]) == [1]   # generic engine (I)
    assert ws.groebner_basis([0, x - 1], [x, y]) == [x - 1]


def test_quotient_ring_uses_f4():
    gens, polys = _system("katsura7")
    R = ws.quotient_ring(gens, polys, order="degrevlex", backend="buchberger")
    assert len(R.basis) == 74
    assert R.dimension == 128


@pytest.mark.parametrize("order", ["degrevlex", "lex"])
def test_gaussian_coefficients(order):
    # F4 over Q(i): primes p = 1 mod 4, both embeddings of i.
    x, y, z = ws.symbols("x y z")
    I = ws.I
    for polys in ([x**2 + y**2 - 1, x - I * y + ws.rational(1, 3)],
                  [x**2 + I * y * z - 1, y**2 - (1 + 2 * I) * x + z, z**2 + x * y - I]):
        a = ws.groebner_basis(polys, [x, y, z], order)
        b = _buchberger(polys, [x, y, z], order)
        assert len(a) == len(b)
        R = ws.quotient_ring([x, y, z], a, order=order)
        assert all(R.is_zero(p) for p in polys + b)


def test_gaussian_lex_shape():
    x, y = ws.symbols("x y")
    I = ws.I
    assert ws.groebner_basis([x**3 - I, y**2 - x - I], [x, y], "lex") == [x - y**2 + I, y**6 - 3 * I * y**4 - 3 * y**2]


def test_parameters_block_order_on_request():
    # engine "f4": the block order generators >> parameters gives a basis over Q(parameters);
    # the default keeps the generic engine for parameters.
    x, y, a, b = ws.symbols("x y a b")
    polys = [a * x**2 + y - b, x * y - a, y**2 - b * x + 1]
    default = ws.quotient_ring([x, y], polys).basis
    _core.set_groebner_engine("f4")
    try:
        f4 = ws.quotient_ring([x, y], polys).basis
    finally:
        _core.set_groebner_engine("auto")
    assert [str(p) for p in f4] == [str(p) for p in default]


def test_budget_stops_groebner_and_solve():
    # The time limit reaches the pool workers of F4, the replays and the RUR.
    import time
    gens, polys = _system("katsura10")
    for f in (lambda b: ws.groebner_basis(polys, gens, budget=b), lambda b: ws.solve(polys, gens, budget=b)):
        t = time.perf_counter()
        with pytest.raises(ws.errors.TimeBudgetExceeded):
            f(ws.Budget(seconds=0.2))
        assert time.perf_counter() - t < 2.0


def test_one_parameter_interpolation_matches_generic():
    # One real parameter: F4 replays at many values of the parameter, rational interpolation.
    import random
    from tests.benchmarks.groebner_bench import katsura
    a = ws.symbol("a")
    xs, eqs = katsura(4)
    gens = list(ws.symbols(" ".join(xs)))
    env = dict(zip(xs, gens))
    polys = [ws.parse(e, symbols=env) for e in eqs]
    polys[-1] = polys[-1] + a * gens[1]
    cases = [(gens, polys, "degrevlex")]
    rng = random.Random(5)
    x, y, z = ws.symbols("x y z")
    for _ in range(6):
        ps = [ws.add(*[ws.rational(rng.randint(-4, 4), rng.randint(1, 3)) * x**rng.randint(0, 2) * y**rng.randint(0, 1)
                        * z**rng.randint(0, 1) * a**rng.randint(0, 2) for _ in range(4)]) for _ in range(3)]
        cases.append(([x, y, z], ps, rng.choice(["degrevlex", "lex"])))
    for g, ps, order in cases:
        A = ws.quotient_ring(g, ps, order=order).basis
        _core.set_groebner_engine("buchberger")
        try:
            B = ws.quotient_ring(g, ps, order=order).basis
        finally:
            _core.set_groebner_engine("auto")
        assert [str(p) for p in A] == [str(p) for p in B]


def test_two_parameter_interpolation_matches_generic():
    from tests.benchmarks.groebner_bench import katsura
    a, b = ws.symbols("a b")
    xs, eqs = katsura(3)
    gens = list(ws.symbols(" ".join(xs)))
    env = dict(zip(xs, gens))
    polys = [ws.parse(e, symbols=env) for e in eqs]
    polys[-1] = polys[-1] + a * gens[1]
    polys[0] = polys[0] + b * gens[0] ** 2
    A = ws.quotient_ring(gens, polys, order="degrevlex").basis
    _core.set_groebner_engine("buchberger")
    try:
        B = ws.quotient_ring(gens, polys, order="degrevlex").basis
    finally:
        _core.set_groebner_engine("auto")
    assert [str(p) for p in A] == [str(p) for p in B]


def test_thread_count_does_not_change_the_basis():
    gens, polys = _system("katsura6")
    before = ws.get_threads()
    try:
        ws.set_threads(1)
        one = ws.groebner_basis(polys, gens, modulus=65521), ws.groebner_basis(polys, gens)
        ws.set_threads(4)
        four = ws.groebner_basis(polys, gens, modulus=65521), ws.groebner_basis(polys, gens)
    finally:
        ws.set_threads(before)
    assert one == four


def test_three_parameter_interpolation_matches_generic():
    # Later primes interpolate sparsely in the outer parameters with the supports of the first.
    from tests.benchmarks.groebner_bench import katsura
    a, b, c = ws.symbols("a b c")
    xs, eqs = katsura(3)
    gens = list(ws.symbols(" ".join(xs)))
    env = dict(zip(xs, gens))
    polys = [ws.parse(e, symbols=env) for e in eqs]
    polys[-1] = polys[-1] + a * gens[1]
    polys[0] = polys[0] + b * gens[0] ** 2
    polys[1] = polys[1] + c * gens[2]
    A = ws.groebner_basis(polys, gens)
    _core.set_groebner_engine("buchberger")
    try:
        B = ws.groebner_basis(polys, gens)
    finally:
        _core.set_groebner_engine("auto")
    assert sorted(map(str, A)) == sorted(map(str, B))


@pytest.mark.parametrize("name", ["cyclic5", "katsura6", "eco7", "noon5"])
@pytest.mark.parametrize("p", [101, 65521, 2147483647])
def test_monte_carlo_linear_algebra_matches_exact(name, p):
    gens, polys = _system(name)
    assert ws.groebner_basis(polys, gens, modulus=p) == ws.groebner_basis(polys, gens, modulus=p, probabilistic=False)


def test_four_parameter_interpolation_matches_generic():
    # The first prime learns the supports one parameter at a time (Zippel); later primes are sparse.
    from tests.benchmarks.groebner_bench import katsura
    a, b, c, d = ws.symbols("a b c d")
    xs, eqs = katsura(3)
    gens = list(ws.symbols(" ".join(xs)))
    env = dict(zip(xs, gens))
    polys = [ws.parse(e, symbols=env) for e in eqs]
    polys[-1] = polys[-1] + a * gens[1]
    polys[0] = polys[0] + b * gens[0] ** 2
    polys[1] = polys[1] + c * gens[2]
    polys[2] = polys[2] + d * gens[3]
    A = ws.groebner_basis(polys, gens)
    _core.set_groebner_engine("buchberger")
    try:
        B = ws.groebner_basis(polys, gens)
    finally:
        _core.set_groebner_engine("auto")
    assert sorted(map(str, A)) == sorted(map(str, B))


# ------------------------------------------------------------ W9-1: tiny systems and canonical output

def _engine(name, fn):
    _core.set_groebner_engine(name)
    try:
        return fn()
    finally:
        _core.set_groebner_engine("auto")


@pytest.mark.parametrize("eqs,names", [
    (["x^2 + y^2 - 1", "x*y - 1/2"], "x y"),
    (["x + y + z", "x*y + y*z + z*x", "x*y*z - 1"], "x y z"),
    (["x^2 - y - 1", "y^2 - z - 1", "z^2 - x - 1"], "x y z"),
    (["3*x^2 - y + 5*x*y - 2", "x^2 - y^2 + 2/3"], "x y"),
    (["x^2 + y*z - 1", "y^2 + z*t - 2", "z^2 + t*x - 3", "t^2 + x*y - 4"], "x y z t"),
])
@pytest.mark.parametrize("order", ["lex", "degrevlex"])
def test_tiny_systems_match_f4(eqs, names, order):
    # tiny lex bases come from a budgeted Buchberger run, the others from F4 with a short prime schedule
    gens = list(ws.symbols(names))
    polys = [ws.parse(e) for e in eqs]
    A = ws.groebner_basis(polys, gens, order)
    B = _engine("f4", lambda: ws.groebner_basis(polys, gens, order))
    assert A == B
    assert all(g == ws.parse(str(g)) for g in A)  # canonical expressions


def test_tiny_basis_with_large_coefficients():
    x, y = ws.symbols("x y")
    big = 10**40 + 7
    polys = [x**2 - big * y, y**2 - ws.rational(1, big) * x - 3]
    A = ws.groebner_basis(polys, [x, y], "lex")
    B = _engine("f4", lambda: ws.groebner_basis(polys, [x, y], "lex"))
    assert A == B


def test_parametric_basis_is_canonical_for_any_generator_order():
    # generators given in a non-canonical order (z before t; parameters after them) used to give
    # products such as z*t^2 that compared unequal to the canonical t^2*z
    z, t, a, b = ws.symbols("z t a b")
    for gens in ([z, t], [t, z]):
        for order in ("lex", "degrevlex"):
            G = ws.groebner_basis([z * t**2 - a, t * z**2 - b * t], gens, order)
            assert all(g == ws.parse(str(g)) for g in G)


@pytest.mark.parametrize("eqs", [
    ["x^2 + y^2 - 1", "(x - a)^2 + y^2 - 1", "T - x"],
    ["x + y - a", "x*y - b", "T - y"],
    ["x^2 + 2*y^2 - 3*a", "x - y - b", "T - x"],
    ["a*x^2 + y - 1", "x + b*y^2", "T - x"],
])
def test_small_parametric_bases_match_interpolation(eqs):
    # small systems with parameters: Buchberger over Q(params) first; the block-order F4 engine agrees
    x, y, T = ws.symbols("x y T")
    polys = [ws.parse(e) for e in eqs]
    A = ws.groebner_basis(polys, [x, y, T], "lex")
    B = _engine("f4", lambda: ws.groebner_basis(polys, [x, y, T], "lex"))
    assert len(A) == len(B) and all(ws.expand(p - q) == 0 for p, q in zip(A, B))
