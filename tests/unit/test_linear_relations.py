"""solve_linear with transcendental or algebraic constants that satisfy relations the kernel does not apply
(sin(2)^2 + cos(2)^2 = 1, cos(4) = 2 cos(2)^2 - 1, log(4) = 2 log(2), sqrt(2) as an atom): a pivot or a right-hand
side that is zero as a value must be treated as zero (wrong rank, wrong 'no solution', division by zero otherwise)."""
import wolfsymb as w
from wolfsymb.algebra import solve_linear

P = w.parse
x, y, z = w.symbol("x"), w.symbol("y"), w.symbol("z")

RELATIONS = {
    "pyth": P("sin(2)^2 + cos(2)^2 - 1"),
    "dbl": P("cos(4) - 2*cos(2)^2 + 1"),
    "log": P("log(4) - 2*log(2)"),
}


def _holds(eqs, sol):
    for e in eqs:
        assert w.simplify(w.substitute(e, dict(sol))) == 0


def test_vanishing_pivot_is_zero():
    for name, r in RELATIONS.items():
        assert w.simplify(r) == 0
        for m in ("auto", "elimination", "paramring"):
            # r x = 1 has no solution; r x = r has x free of constraint
            assert not solve_linear([r * x - 1], [x], m).consistent, (name, m)
            s = solve_linear([r * x + y - 1, 2 * r * x + 2 * y - 2], [x, y], m)
            assert s.consistent and s.rank == 1 and s.free == [x], (name, m)
            assert dict(s) == {y: w.number(1)}, (name, m)
            _holds([r * x + y - 1, 2 * r * x + 2 * y - 2], s)


def test_rank_with_relation_three_unknowns():
    c2, c4 = P("cos(2)"), P("cos(4)")
    eqs = [c4 * x + (2 * c2**2 - 1) * y + z, x + y]
    s = solve_linear(eqs, [x, y, z])
    assert s.consistent and s.rank == 2 and dict(s) == {x: -y, z: 0}


def test_algebraic_atom_sqrt2():
    t = P("sqrt(2)")
    s = solve_linear([t * x + y, 2 * x + t * y], [x, y])  # singular: t*(t x + y) = 2 x + t y
    assert s.consistent and s.rank == 1
    _holds([t * x + y, 2 * x + t * y], s)
    assert not solve_linear([t * x + y - 1, 2 * x + t * y - 5], [x, y]).consistent
    s = solve_linear([t * x + y - 1, 2 * x + t * y - t], [x, y])
    assert s.consistent and s.rank == 1
    _holds([t * x + y - 1, 2 * x + t * y - t], s)


def test_one_parameter_many_rows_algebraic():
    t = P("sqrt(2)")
    eqs = [(i + 1) * x + t * y * (i % 3) + (i % 2) * z for i in range(10)] + [t * t * x - 2 * x]
    for m in ("auto", "elimination"):
        s = solve_linear(eqs, [x, y, z], m)
        assert s.consistent and s.rank == 3 and dict(s) == {x: 0, y: 0, z: 0}


def test_independent_atoms_unchanged():
    # no relation: generic pivots stay nonzero, the symbolic answer is returned as before
    c, s_ = P("cos(2)"), P("sin(2)")
    s = solve_linear([c * x + s_ * y - 1, s_ * x - c * y], [x, y])
    assert s.consistent and s.rank == 2
    assert w.simplify(dict(s)[x] - c) == 0 or w.simplify(dict(s)[x] * (c * c + s_ * s_) - c) == 0


def test_atoms_related_only_through_the_ring():
    # exp(3) = exp(3/2)^2 and sqrt(6) = sqrt(2) sqrt(3) are separate atoms; the 2x2 systems are singular
    for eqs in ([P("exp(3)") * x + P("exp(3/2)") * y, P("exp(3/2)") * x + y],
                [P("sqrt(6)") * x + P("sqrt(2)") * y, P("sqrt(3)") * x + y]):
        s = solve_linear(eqs, [x, y])
        assert s.consistent and s.rank == 1 and s.free == [y]
        _holds(eqs, s)
    assert not solve_linear([P("sqrt(6)") * x + P("sqrt(2)") * y - 1, P("sqrt(3)") * x + y - 5], [x, y]).consistent


def test_symbolic_atoms():
    a = w.symbol("a")
    assert not solve_linear([P("sin(a)^2 + cos(a)^2 - 1") * x - 1, y], [x, y]).consistent
    eqs = [P("sqrt(a)") * x + y, a * x + P("sqrt(a)") * y]
    s = solve_linear(eqs, [x, y])
    assert s.consistent and s.rank == 1
