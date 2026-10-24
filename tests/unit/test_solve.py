"""solve: zero-dimensional systems through F4 and a rational univariate representation."""

import pytest

import wolfsymb as ws
from tests.benchmarks.groebner_bench import SYSTEMS

x, y, z = ws.symbols("x y z")


def _system(name):
    xs, eqs = SYSTEMS[name]
    syms = list(ws.symbols(" ".join(xs)))
    env = dict(zip(xs, syms))
    return syms, [ws.parse(e, symbols=env) for e in eqs]


def _residual(polys, sol):
    """Largest |p(sol)| with the balls' midpoints plugged in (mpmath, 50 digits)."""
    import mpmath as mp
    mp.mp.dps = 50
    env = {str(k): mp.mpc(mp.mpf(v.real), mp.mpf(v.imag)) for k, v in sol.items()}
    env["I"] = mp.mpc(0, 1)
    return max(abs(eval(str(p).replace("^", "**"), dict(env))) for p in polys)


def test_rational_solutions():
    S = ws.solve([x**2 + y**2 - 5, x * y - 2], [x, y])
    assert len(S) == 4 and S.dimension == 4
    assert sorted((int(str(s[x])), int(str(s[y]))) for s in S) == [(-2, -1), (-1, -2), (1, 2), (2, 1)]
    assert len(S.real()) == 4


def test_quadratic_factors_give_radicals():
    S = ws.solve([x**2 + y + z - 1, x + y**2 + z - 1, x + y + z**2 - 1], [x, y, z])
    assert len(S) == 5 and S.dimension == 8
    assert sorted(S.multiplicities()) == [1, 1, 2, 2, 2]
    exact = {tuple(str(s[v]) for v in (x, y, z)) for s in S}
    assert ("sqrt(2) - 1",) * 3 in exact and ("-sqrt(2) - 1",) * 3 in exact


def test_algebraic_numbers():
    S = ws.solve([x**3 - x - 1, y - x**2], [x, y])
    assert len(S) == 3
    a = S[0][x]
    assert isinstance(a, ws.AlgebraicNumber)
    t = ws.symbol("t")
    assert ws.expand(a.minimal_polynomial(t) - (t**3 - t - 1)) == 0
    assert abs(complex(a.n(20)) - 1.324717957244746) < 1e-12   # the real root comes first
    for s in S.numeric(25):
        assert _residual([x**3 - x - 1, y - x**2], s) < 1e-20


def test_complex_and_real():
    S = ws.solve([x**2 + 1, y - x], [x, y])
    assert [str(s[x]) for s in S] == ["-I", "I"]
    assert S.real() == []


def test_no_solution_and_positive_dimension():
    assert len(ws.solve([x * y - 1, x], [x, y])) == 0
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.solve([x * y - 1], [x, y])


def test_string_and_pair_equations():
    S = ws.solve(["x^2 == 2", (y, x + 1)], ["x", "y"])
    assert len(S) == 2


@pytest.mark.parametrize("name,count,real", [("cyclic5", 70, 10), ("katsura6", 64, 32), ("eco7", 32, 8)])
def test_benchmark_systems(name, count, real):
    gens, polys = _system(name)
    S = ws.solve(polys, gens)
    assert len(S) == count
    R = S.real(30)
    assert len(R) == real
    for s in R[:5]:
        assert _residual(polys, s) < 1e-15


def test_ideal_dimension():
    assert ws.ideal_dimension([x * y - 1, y * z], [x, y, z]) == (1, [x])
    assert ws.ideal_dimension([x**2 + y**2 + z**2 - 1], [x, y, z])[0] == 2
    assert ws.ideal_dimension([x - 1, y - 2, z], [x, y, z]) == (0, [])
    assert ws.ideal_dimension([x, x - 1], [x, y]) == (-1, [])
    with pytest.raises(ws.errors.UnsupportedDomainError, match="dimension 1"):
        ws.solve([x * y - 1, y * z - x], [x, y, z])


def test_gaussian_coefficients():
    I = ws.I
    S = ws.solve([x**2 + I * y - 1, y**2 - x - I], [x, y])
    assert len(S) == 4
    for s in S.numeric(30):
        assert _residual([x**2 + I * y - 1, y**2 - x - I], s) < 1e-25
    u = ws.symbol("u")
    S = ws.solve([(u + I / 2) ** 3 - (u - I / 2) ** 3], [u])   # Bethe-type: u = cot(k pi/3)/2
    assert sorted(str(s[u]) for s in S) == ["-sqrt(3) / 6", "sqrt(3) / 6"]
    R = S.real(20)
    assert len(R) == 2   # the representation is rational here, so these are certified real roots
