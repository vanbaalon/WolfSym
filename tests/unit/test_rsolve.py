"""Core plan C7: rsolve (linear constant and polynomial coefficients, first order, nonlinear classes, initial
values) and generating functions.

Every closed form is checked (a) by substituting it back into the recurrence and simplifying to exactly 0 (after
``normalize_shifts``; closed forms with 1F1 heads, whose contiguous relations the simplifier does not know, are
checked numerically at integers instead) and (b) against the first 30 terms computed by iterating the recurrence
with exact rationals.
"""
import math
from fractions import Fraction

import pytest

import wolfsymb as ws
from wolfsymb import api
from wolfsymb.calculus import substitute_function
from wolfsymb.errors import UndefinedValueError, UnsupportedDomainError, UsageError
from wolfsymb.rsolve import (PartialSolution, _unfact, generating_function, normalize_shifts, rsolve,
                             series_coefficient)

n, a, x = api.symbols("n a x")
f = api.function("f", 1)
N_TERMS = 30


def symbolic_zero(sol, lhs, rhs=0):
    r = substitute_function(api._as_expr(lhs) - api._as_expr(rhs), f(n), sol)
    r = normalize_shifts(r, n)
    return api.simplify(api.together(api.expand(r))) == 0


def value_at(sol, k):
    """The value of a closed form at the integer k: a Fraction when it simplifies to an exact rational, else a
    complex float (30 digits through Arb)."""
    v = api.substitute(sol, {n: k})
    if "^(1/3)" not in str(sol):                # Cardano radicals: exact simplification is far too slow
        v = api.simplify(v)
    if v.kind == "number":
        try:
            q = v.to_python()
            if isinstance(q, (int, Fraction)):
                return Fraction(q)
        except TypeError:
            pass
    b = api.evaluate(_unfact(v), backend="arb", digits=40)
    return complex(float(b.real), float(b.imag))


def iterate(step, init, count=N_TERMS):
    seq = [Fraction(v) for v in init]
    while len(seq) < count:
        seq.append(Fraction(step(len(seq) - len(init), seq)))
    return seq


def assert_terms(sol, seq, tol=1e-9):
    for k, expect in enumerate(seq):
        got = value_at(sol, k)
        if isinstance(got, Fraction):
            assert got == expect, (k, got, expect)
        else:
            assert abs(got - complex(expect)) <= tol * max(1.0, abs(expect)), (k, got, expect)


def solve_and_check(eqs, inits, step, init_values, lhs=None, rhs=None, symbolic=True):
    sol = rsolve(list(eqs) + [(f(k), v) for k, v in inits.items()], f(n), n)
    assert_terms(sol, iterate(step, init_values))
    if symbolic:
        assert symbolic_zero(sol, lhs, rhs)
    return sol


# ------------------------------------------------------------------ constant coefficients

def test_fibonacci():
    lhs, rhs = f(n + 2), f(n + 1) + f(n)
    sol = solve_and_check([(lhs, rhs)], {0: 0, 1: 1}, lambda m, s: s[m] + s[m + 1], [0, 1], lhs, rhs)
    assert "sqrt(5)" in str(sol) and "C1" not in str(sol)


def test_fibonacci_general_solution_has_constants():
    lhs, rhs = f(n + 2), f(n + 1) + f(n)
    sol = rsolve((lhs, rhs), f(n), n)
    assert {str(s) for s in api.free_symbols(sol)} == {"n", "C1", "C2"}
    assert symbolic_zero(sol, lhs, rhs)


def test_lucas():
    lhs, rhs = f(n + 2), f(n + 1) + f(n)
    sol = solve_and_check([(lhs, rhs)], {0: 2, 1: 1}, lambda m, s: s[m] + s[m + 1], [2, 1], lhs, rhs)
    assert value_at(sol, 10) == 123


def test_backward_form_and_single_initial_value_left_over_constant():
    lhs, rhs = f(n), f(n - 1) + f(n - 2)
    sol = solve_and_check([(lhs, rhs)], {0: 0, 1: 1}, lambda m, s: s[m] + s[m + 1], [0, 1], lhs, rhs)
    assert value_at(sol, 12) == 144
    one = rsolve([(f(n + 2), f(n + 1) + f(n)), (f(0), 1)], f(n), n)
    assert {str(s) for s in api.free_symbols(one)} == {"n", "C1"}
    assert value_at(api.substitute(one, {api.symbol("C1"): 0}), 0) == 1


def test_double_root_gives_n_times_power():
    lhs, rhs = f(n + 2), 4 * f(n + 1) - 4 * f(n)
    sol = solve_and_check([(lhs, rhs)], {0: 0, 1: 2}, lambda m, s: 4 * s[m + 1] - 4 * s[m], [0, 2], lhs, rhs)
    assert api.simplify(sol - n * 2 ** n) == 0
    triple = rsolve((f(n + 3), 6 * f(n + 2) - 12 * f(n + 1) + 8 * f(n)), f(n), n)
    assert {str(s) for s in api.free_symbols(triple)} == {"n", "C1", "C2", "C3"}
    assert api.degree(api.expand(triple / 2 ** n), n) == 2
    assert symbolic_zero(triple, f(n + 3), 6 * f(n + 2) - 12 * f(n + 1) + 8 * f(n))


def test_complex_roots_give_trigonometric_forms():
    lhs, rhs = f(n + 2), f(n + 1) - f(n)
    sol = solve_and_check([(lhs, rhs)], {0: 0, 1: 1}, lambda m, s: s[m + 1] - s[m], [0, 1], lhs, rhs)
    assert "sin" in str(sol) and "I" not in str(sol)
    lhs, rhs = f(n + 2), 2 * f(n + 1) - 4 * f(n)       # roots 1 +- I sqrt(3) = 2 exp(+-I pi/3)
    sol = solve_and_check([(lhs, rhs)], {0: 1, 1: 3}, lambda m, s: 2 * s[m + 1] - 4 * s[m], [1, 3], lhs, rhs)
    assert "cos" in str(sol) and "sin" in str(sol)
    lhs, rhs = f(n + 2), -f(n)                          # period 4
    sol = solve_and_check([(lhs, rhs)], {0: 1, 1: 0}, lambda m, s: -s[m], [1, 0], lhs, rhs)
    assert value_at(sol, 4) == 1 and value_at(sol, 2) == -1


def test_inhomogeneous_exponential():
    lhs, rhs = f(n + 1), 3 * f(n) + 2 ** n
    sol = solve_and_check([(lhs, rhs)], {0: 1}, lambda m, s: 3 * s[m] + 2 ** m, [1], lhs, rhs)
    assert api.simplify(sol - (2 * 3 ** n - 2 ** n)) == 0


def test_inhomogeneous_polynomial():
    lhs, rhs = f(n + 1), f(n) + n ** 2
    sol = solve_and_check([(lhs, rhs)], {0: 0}, lambda m, s: s[m] + m ** 2, [0], lhs, rhs)   # resonant with root 1
    assert api.simplify(sol - n * (n - 1) * (2 * n - 1) / 6) == 0
    lhs, rhs = f(n + 2), 3 * f(n + 1) - 2 * f(n) + n ** 2 + 1
    solve_and_check([(lhs, rhs)], {0: 1, 1: 2}, lambda m, s: 3 * s[m + 1] - 2 * s[m] + m ** 2 + 1, [1, 2], lhs, rhs)


def test_inhomogeneous_resonance_and_trig_and_products():
    lhs, rhs = f(n + 1), 2 * f(n) + 2 ** n
    sol = solve_and_check([(lhs, rhs)], {0: 1}, lambda m, s: 2 * s[m] + 2 ** m, [1], lhs, rhs)
    assert "n" in str(sol)
    lhs, rhs = f(n + 2), -f(n) + ws.cos(n * ws.pi / 3)
    cos6 = [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)]
    sol = rsolve([(lhs, rhs), (f(0), 0), (f(1), 0)], f(n), n)
    assert symbolic_zero(sol, lhs, rhs) and "I" not in str(sol)
    assert_terms(sol, iterate(lambda m, s: -s[m] + cos6[m % 6], [0, 0]))
    lhs, rhs = f(n + 1), f(n) + n * 2 ** n
    solve_and_check([(lhs, rhs)], {0: 1}, lambda m, s: s[m] + m * 2 ** m, [1], lhs, rhs)


def test_order3_irrational_roots():
    lhs, rhs = f(n + 3), 2 * f(n + 2) + 2 * f(n + 1) - 4 * f(n)    # (x - 2)(x^2 - 2)
    sol = solve_and_check([(lhs, rhs)], {0: 1, 1: 0, 2: 3}, lambda m, s: 2 * s[m + 2] + 2 * s[m + 1] - 4 * s[m],
                          [1, 0, 3], lhs, rhs)
    assert "sqrt(2)" in str(sol)


def test_irreducible_cubic_uses_radicals_from_roots():
    lhs, rhs = f(n + 3), f(n + 1) + 2 * f(n)                       # x^3 - x - 2 is irreducible
    eqs = [(lhs, rhs), (f(0), 1), (f(1), 0), (f(2), 0)]
    sol = rsolve(eqs, f(n), n)
    seq = iterate(lambda m, s: s[m + 1] + 2 * s[m], [1, 0, 0], 12)
    assert_terms(sol, seq, tol=1e-8)


def test_quintic_gives_root_objects_without_crashing():
    sol = rsolve([(f(n + 5), f(n + 1) - f(n))], f(n), n)
    assert "root(" in str(sol) and "C5" in str(sol)


# ------------------------------------------------------------------ first order, hypergeometric

def test_factorial_first_order():
    lhs, rhs = f(n + 1), (n + 1) * f(n)
    sol = solve_and_check([(lhs, rhs)], {0: 1}, lambda m, s: (m + 1) * s[m], [1], lhs, rhs)
    assert api.simplify(_unfact(sol) - api.gamma(n + 1)) == 0
    gen = rsolve((lhs, rhs), f(n), n)
    assert symbolic_zero(gen, lhs, rhs) and "C1" in str(gen)


def test_first_order_symbolic_ratio_and_inhomogeneous():
    sol = rsolve([(f(n + 1), a * f(n) + 1), (f(0), 0)], f(n), n)
    assert api.simplify(api.together(sol - (a ** n - 1) / (a - 1))) == 0
    sol = rsolve([(f(n + 1), a * f(n)), (f(0), 3)], f(n), n)
    assert api.simplify(sol - 3 * a ** n) == 0


def test_first_order_sum_closed_form():
    lhs, rhs = f(n + 1), f(n) + n * ws.gamma(n + 1)                 # f(n) = n! - 1
    sol = solve_and_check([(lhs, rhs)], {0: 0}, lambda m, s: s[m] + m * math.factorial(m), [0], lhs, rhs, symbolic=False)
    assert api.simplify(_unfact(sol) - (api.gamma(n + 1) - 1)) == 0
    lhs, rhs = f(n + 1), f(n) + 1 / (n + 1)                         # harmonic numbers
    sol = rsolve([(lhs, rhs), (f(0), 0)], f(n), n)
    assert_terms(sol, iterate(lambda m, s: s[m] + Fraction(1, m + 1), [0]))


def test_first_order_polynomial_coefficient_with_rational_inhomogeneity():
    lhs, rhs = f(n + 1), (n + 1) / (n + 2) * f(n) + 1
    solve_and_check([(lhs, rhs)], {0: 0}, lambda m, s: Fraction(m + 1, m + 2) * s[m] + 1, [0], lhs, rhs, symbolic=False)


def test_catalan_hypergeometric():
    lhs, rhs = f(n + 1), 2 * (2 * n + 1) / (n + 2) * f(n)
    sol = solve_and_check([(lhs, rhs)], {0: 1}, lambda m, s: Fraction(2 * (2 * m + 1), m + 2) * s[m], [1], lhs, rhs)
    assert value_at(sol, 5) == 42 and value_at(sol, 10) == 16796


def test_derangements():
    lhs, rhs = f(n + 2), (n + 1) * (f(n + 1) + f(n))
    sol = rsolve([(lhs, rhs), (f(0), 1), (f(1), 0)], f(n), n)
    seq = iterate(lambda m, s: (m + 1) * (s[m + 1] + s[m]), [1, 0])
    assert seq[:7] == [1, 0, 1, 2, 9, 44, 265]
    assert_terms(sol, seq)
    # first-order form f(n+1) = (n+1) f(n) + (-1)^(n+1)
    sol1 = rsolve([(f(n + 1), (n + 1) * f(n) + (-1) ** (n + 1)), (f(0), 1)], f(n), n)
    assert_terms(sol1, seq)


def test_two_hypergeometric_solutions_span_order_two():
    # solutions n! and 2^n
    lhs = -2 * n * (n + 1) * f(n) + (n ** 2 + 3 * n - 2) * f(n + 1) + (1 - n) * f(n + 2)
    sol = rsolve((lhs, 0), f(n), n)
    assert {str(s) for s in api.free_symbols(sol)} == {"n", "C1", "C2"}
    assert symbolic_zero(sol, lhs)
    sol = rsolve([(lhs, 0), (f(0), 1), (f(1), 1)], f(n), n)
    assert api.simplify(_unfact(sol) - api.gamma(n + 1)) == 0


def test_partial_results_are_never_a_general_solution():
    eq = (f(n + 2), n * f(n + 1) + f(n))                          # no hypergeometric or d'Alembertian solution
    with pytest.raises(UnsupportedDomainError):
        rsolve(eq, f(n), n)
    part = rsolve(eq, f(n), n, partial=True)
    assert isinstance(part, PartialSolution) and not part.complete and part.order == 2


def test_unsupported_and_errors():
    with pytest.raises(UnsupportedDomainError):
        rsolve((f(n + 1), (n ** 2 + 1) * f(n)), f(n), n)         # product without a closed form
    with pytest.raises(UnsupportedDomainError):
        rsolve((f(2 * n), f(n)), f(n), n)                         # not a shift recurrence
    with pytest.raises(UnsupportedDomainError):
        rsolve((f(n + 1), 1 / (f(n) + n)), f(n), n)               # nonlinear outside the classes
    with pytest.raises(UndefinedValueError):
        rsolve([(f(n + 1), 2 * f(n)), (f(0), 1), (f(1), 3)], f(n), n)
    with pytest.raises(UsageError):
        rsolve((a, 1), f(n), n)


# ------------------------------------------------------------------ nonlinear

def test_power_law_recurrences():
    sol = rsolve([(f(n + 1), f(n) ** 2), (f(0), 3)], f(n), n)
    assert_terms(sol, iterate(lambda m, s: s[m] ** 2, [3], 6))
    sol = rsolve([(f(n + 1), 3 * f(n) ** 2), (f(0), 1)], f(n), n)
    assert_terms(sol, iterate(lambda m, s: 3 * s[m] ** 2, [1], 8))
    gen = rsolve((f(n + 1), f(n) ** 2), f(n), n)
    assert "C1" in str(gen)


def test_riccati_moebius():
    step = lambda m, s: (2 * s[m] + 1) / (s[m] + 1)                 # noqa: E731
    sol = rsolve([(f(n + 1) * (f(n) + 1), 2 * f(n) + 1), (f(0), 1)], f(n), n)
    assert_terms(sol, iterate(step, [1], 20), tol=1e-9)
    gen = rsolve((f(n + 1) * (f(n) + 1), 2 * f(n) + 1), f(n), n)
    assert "C1" in str(gen)


# ------------------------------------------------------------------ generating functions and script

def test_generating_function():
    assert api.simplify(generating_function(2 ** n, n, x) - 1 / (1 - 2 * x)) == 0
    assert api.simplify(generating_function(n, n, x) - x / (1 - x) ** 2) == 0
    assert api.simplify(generating_function(1 / ws.gamma(n + 1), n, x) - ws.exp(x)) == 0


def test_series_coefficient_inverts_generating_function():
    fib = series_coefficient(1 / (1 - x - x ** 2), x, n)
    seq = iterate(lambda m, s: s[m] + s[m + 1], [1, 1], 20)
    assert_terms(fib, seq)
    assert_terms(series_coefficient(1 / (1 - x) ** 3, x, n), [Fraction((k + 1) * (k + 2), 2) for k in range(20)])
    assert_terms(series_coefficient((1 + x) / (1 - x + x ** 2), x, n),
                 [Fraction(v) for v in [1, 2, 1, -1, -2, -1] * 3])
    with pytest.raises(UnsupportedDomainError):
        series_coefficient(1 / (1 - x) + x ** 3, x, n)


def test_script_bindings():
    import io
    from wolfsymb.script import Interpreter
    buf = io.StringIO()
    it = Interpreter(buf, echo=True)
    it.echo_source = False
    it.run("rsolve({f(n+1) = 2*f(n), f(0) = 3}, f, n)\n"
           "rsolve({f(n+2) = f(n+1) + f(n), f(0) = 0, f(1) = 1}, f(n), n)\n"
           "generatingFunction(2^n, n, x)\n", "<test>")
    out = buf.getvalue().strip().split("\n")
    assert out[0] == "3 * 2^n"
    assert "sqrt(5)" in out[1]
    assert out[2].replace(" ", "") in ("-1/(2*x-1)", "1/(1-2*x)")


# ------------------------------------------------------------ W9-1: characteristic roots without the simplifier search

@pytest.mark.parametrize("c1,c0,init,expected", [
    (1, 1, (0, 1), "-sqrt(5) * ((-(sqrt(5) - 1) / 2)^n - ((sqrt(5) + 1) / 2)^n) / 5"),
    (2, 1, (0, 1), "-sqrt(2) * ((1 - sqrt(2))^n - (sqrt(2) + 1)^n) / 4"),           # Mathematica's form
    (4, -1, (1, 2), "((2 - sqrt(3))^n + (sqrt(3) + 2)^n) / 2"),
    (1, 1, (2, 1), "(-(sqrt(5) - 1) / 2)^n + ((sqrt(5) + 1) / 2)^n"),
])
def test_quadratic_characteristic_roots_closed_form(c1, c0, init, expected):
    # f(n+2) = c1 f(n+1) + c0 f(n): the roots are proved exactly and the constants fitted without simplify
    lhs, rhs = f(n + 2), c1 * f(n + 1) + c0 * f(n)
    sol = rsolve([(lhs, rhs), (f(0), init[0]), (f(1), init[1])], f(n), n)
    assert str(sol) == expected
    vals = [Fraction(init[0]), Fraction(init[1])]
    for m in range(2, 12):
        vals.append(c1 * vals[-1] + c0 * vals[-2])
    for m, v in enumerate(vals):
        assert abs(complex(ws.evaluate(api.substitute(sol, {n: ws.number(m)}), backend="arb", digits=30)) - float(v)) < 1e-9 * max(1, abs(v))


def test_repeated_irrational_roots():
    # (lambda^2 - lambda - 1)^2: n r^n terms, proved by the vanishing derivative of the characteristic polynomial
    lhs = f(n + 4) - 2 * f(n + 3) - f(n + 2) + 2 * f(n + 1) + f(n)
    sol = rsolve([lhs, f(0), f(1) - 1, f(2) - 1, f(3) - 2], f(n), n)
    vals = [0, 1, 1, 2]
    for m in range(4, 14):
        vals.append(2 * vals[-1] + vals[-2] - 2 * vals[-3] - vals[-4])
    for m, v in enumerate(vals):
        assert abs(complex(ws.evaluate(api.substitute(sol, {n: ws.number(m)}), backend="arb", digits=30)) - v) < 1e-9 * max(1, abs(v))
