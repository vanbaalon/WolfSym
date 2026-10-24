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
    S = ws.solve([x * y - 1], [x, y])  # a curve: x is free
    assert isinstance(S, ws.ParametricSolutions) and S.free == (x,) and S.dimension == 1
    assert [dict(s) for s in S] == [{x: x, y: 1 / x}]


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
    S = ws.solve([x * y - 1, y * z - x], [x, y, z])
    assert S.dimension == 1 and len(S.free) == 1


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


a, b = ws.symbols("a b")


def _vanishes(eqs, sol):
    return all(ws.expand(ws.together(ws.substitute(e, sol))) == 0 for e in eqs)


def test_parametric_quadratic_and_linear():
    eqs = [x**2 + y**2 - a, x - y - b]
    S = ws.solve(eqs, [x, y])
    assert isinstance(S, ws.ParametricSolutions) and S.parameters == (a, b) and len(S) == 2
    assert all(_vanishes(eqs, s) for s in S)
    assert "sqrt(2 * a - b^2)" in str(S[0][x])
    S = ws.solve([a * x - 1], [x])
    assert [dict(s) for s in S] == [{x: 1 / a}] and S.conditions == [a]
    assert len(ws.solve([x**2 - a, x - 1, x - 2], [x])) == 0


def test_parametric_algebraic_functions_specialise():
    eqs = [x**3 - a * x + b, y - x**2]
    S = ws.solve(eqs, [x, y])
    assert len(S) == 3
    v = S[0][y]
    assert isinstance(v, ws.AlgebraicFunction) and v.f == (b, -a, 0, 1)
    at = S.at({a: 3, b: 1})
    assert len(at) == 3
    for s in at.numeric(30):
        assert _residual([ws.substitute(e, {a: 3, b: 1}) for e in eqs], s) < 1e-25
    assert len(v.at({a: 3, b: 1})) == 3


def test_parametric_katsura_with_parameter():
    xs = ws.symbols("x0 x1 x2 x3")
    n = 3
    eqs = [sum(xs[abs(l)] * xs[abs(m - l)] for l in range(-n, n + 1) if abs(m - l) <= n) - xs[m] for m in range(n)]
    eqs.append(sum(xs[abs(l)] for l in range(-n, n + 1)) - a)
    S = ws.solve(eqs, list(xs))
    assert len(S) == 8
    assert S.at({a: 1}).dimension == 8


def test_positive_dimensional_circle():
    S = ws.solve([x**2 + y**2 - 1], [x, y])
    assert S.free == (y,) and len(S) == 2
    assert {str(s[x]) for s in S} == {"-sqrt(1 - y^2)", "sqrt(1 - y^2)"}


def test_parametric_conditions_cases_and_multiplicities():
    S = ws.solve([x**2 + y**2 - a, x - y - b], [x, y])
    assert S.conditions == [2 * a - b**2] and S.multiplicities() == [1, 1]
    [(g, R)] = S.cases()  # tangency: one double solution with a = b^2/2
    assert g == 2 * a - b**2 and len(R) == 1
    assert dict(R[0]) == {x: b / 2, y: -b / 2, a: b**2 / 2}
    S = ws.solve([(x - a) ** 2 * (x - 1)], [x])
    assert S.multiplicities() == [1, 2]
    [(g, R)] = S.cases()
    assert g == a - 1 and len(R) == 1 and R.dimension == 3
    S = ws.solve([a * x**2 - 1], [x])
    assert [len(R) for g, R in S.cases()] == [0]
    # Outside the conditions the specialised system has exactly the generic solutions.
    S = ws.solve([x**3 - a * x + b, y - x**2], [x, y])
    assert S.conditions == [4 * a**3 - 27 * b**2]
    assert len(S.at({a: 5, b: 1})) == 3 and len(S.at({a: 3, b: 2})) == 2


def test_resultant_and_discriminant():
    assert ws.resultant(x**2 - a, x - b, x) == b**2 - a
    assert ws.discriminant(x**3 - a * x + b, x) == 4 * a**3 - 27 * b**2
