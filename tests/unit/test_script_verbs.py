"""Round-2 script verbs: derivatives at points and dsolve initial conditions, lieAlgebra, index helpers,
changeCoordinates, systems with multiple solutions."""

import io

import wolfsymb as w
from wolfsymb import _core
from wolfsymb.script import run_text


def run(src):
    out = io.StringIO()
    it = run_text(src, out=out)
    assert it.failed == [], out.getvalue()
    return it


def test_derivatives_at_points_parse_print_and_evaluate():
    for s in ["y'(0) = 1", "u''(a + 1)", "dsolve(e, y(x), y(0) = 1, y'(0) = 0)"]:
        obj = _core.facet_convert(s, "surface", "object")
        assert _core.facet_convert(obj, "object", "surface") == s
    run("g(t) := t^3\ncheck(g'(2) = 12)\ncheck(g''(1) = 6)\nd := y'(0)\n")


def test_dsolve_with_initial_conditions():
    run("""
s := dsolve(diff[x, x](y(x)) + y(x) = 0, y(x), y(0) = 1, y'(0) = 2)
check(s = cos(x) + 2 sin(x))
t := dsolve(diff[x](y(x)) = y(x), y(x), y(0) = 3)
check(t = 3 exp(x))
b := dsolve(diff[x](y(x)) + y(x) = y(x)^2, y(x), y(0) = 1/2)
check(b = 1 / (1 + exp(x)))
""")


def test_lie_algebra_from_structure_constants():
    run("""
so3 := lieAlgebra({Lx, Ly, Lz}, (i, j) |-> I sum[k : 0 .. 2](epsilon(i, j, k) part({Lx, Ly, Lz}, k + 1)))
check(comm(Lx, Ly) = I Lz)
check(comm(Lz, Lx) = I Ly)
check(comm(Lx^2 + Ly^2 + Lz^2, Lx) = 0)
sl2 := lieAlgebra({e, f, h}, (i, j) |-> part({{0, h, -2 e}, {0, 0, 2 f}, {0, 0, 0}}, i + 1, j + 1))
check(comm(e, f) = h)
check(comm(h, f) = -2 f)
""")


def test_index_helpers_and_coordinate_changes():
    run("""
assume(r > 0)
flat := metric(diag(1, 1), {x, y})
polar := changeCoordinates(flat, {x -> r cos(t), y -> r sin(t)}, {r, t})
check(components(polar) = {{1, 0}, {0, r^2}})
check(ricciScalar(polar) = 0)
sph := metric(diag(-(1 - 2 M/r), 1/(1 - 2 M/r), r^2, r^2 sin(th)^2), {tt, r, th, ph})
ul := lower(sph, {1, 0, 0, 0})
check(ul = {2 M/r - 1, 0, 0, 0})
check(raise(sph, ul) = {1, 0, 0, 0})
F := {{0, E1, 0, 0}, {-E1, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}
check(part(mixed(sph, F), 1, 2) = -E1 / (1 - 2 M/r))
check(part(raise(sph, F), 1, 2) = -E1)
check(part(lower(sph, raise(sph, F, 0), 0), 1, 2) = E1)
check(changeCoordinates(x^2 + y^2, {x -> r cos(t), y -> r sin(t)}) = r^2)
""")


def test_systems_with_multiple_solutions_and_no_threading():
    x, y, z = w.symbols("x y z")
    assert w.solve([x**2 + y**2 + z**2 - 3, x * y * z - 1, x + y + z - 3], [x, y, z]).exact() == [{x: 1, y: 1, z: 1}]
    sols = w.solve([(x - 1) ** 2 * (x + 2), y ** 2 - x], [x, y]).exact()
    assert len(sols) == 4 and {x: 1, y: 1} in sols
    it = run("s := solve({x^2 + y^2 + z^2 = 3, x y z = 1, x + y + z = 3}, {x, y, z})\n")
    assert str(it.env["s"]) == "[[x -> 1, y -> 1, z -> 1]]"
