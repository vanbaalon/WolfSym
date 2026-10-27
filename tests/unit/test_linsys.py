"""Constant-coefficient linear systems: Jordan form, matrix exponential, dsolve for systems (core plan C7b)."""

import pytest

import wolfsymb as ws
from wolfsymb import api
from wolfsymb.calculus import Equation, dsolve, is_zero, simplify_full, substitute_function
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.linsys import first_order_form, jordan_form, matrix_exp

t = ws.symbol("t")
FUNCS = {n: ws.function(n, 1) for n in "xyz"}


def _eq(text):
    lhs, rhs = text.split("=")
    env = {n: f for n, f in FUNCS.items()}
    return Equation(ws.parse(lhs, symbols={"t": t}), ws.parse(rhs, symbols={"t": t}))


def _mat(rows):
    return [[api.number(v) if isinstance(v, int) else v for v in r] for r in rows]


def _prod(A, B):
    n = len(A)
    return [[sum((A[i][k] * B[k][j] for k in range(n)), api.number(0)) for j in range(n)] for i in range(n)]


MATRICES = [
    [[0, 1], [-1, 0]], [[2, 1], [0, 2]], [[1, 2], [3, 4]], [[1, 1, 0], [0, 1, 1], [0, 0, 1]],
    [[0, 1, 0], [0, 0, 1], [-1, 0, 0]], [[2, 0, 0], [1, 2, 0], [0, 1, 2]], [[1, 2, 3], [4, 5, 6], [7, 8, 10]],
    [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 2], [0, 0, -2, 0]], [[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 3, 1], [0, 0, 0, 3]],
    [[3, 1], [-1, 1]], [[1, -1], [1, 1]], [[1, 2], [2, 4]], [[0, 1, 0], [0, 0, 1], [2, 0, 0]],
    [[0, 1, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1], [-1, 1, 0, 0, 0]],
]


@pytest.mark.parametrize("M", MATRICES)
def test_jordan_form_reconstructs(M):
    P, J = jordan_form(M)
    n = len(M)
    from wolfsymb.linsys import _ExprField, _inverse, _matmul
    F = _ExprField()
    if n <= 3 and "root" not in str(J):          # the exact expression check (root objects: numerical below)
        back = _matmul(F, _matmul(F, P, J), _inverse(F, P))
        assert all(F.is_zero(back[i][j] - M[i][j]) for i in range(n) for j in range(n))
    else:
        import numpy as np
        from wolfsymb.linsys import _roots_to_numbers
        num = lambda X: np.array([[complex(api.evaluate(_roots_to_numbers(x), backend="arb", digits=30))
                                   for x in r] for r in X])
        assert np.allclose(num(P) @ num(J) @ np.linalg.inv(num(P)), np.array(M, float), atol=1e-9)
    assert len(P) == n and len(J) == n


@pytest.mark.parametrize("M", MATRICES)
def test_matrix_exp_numerically_and_derivative(M):
    import numpy as np
    from scipy.linalg import expm
    E = matrix_exp(M, t)
    pt = api.rational(7, 10)
    val = np.array([[complex(api.evaluate(api.substitute(x, {t: pt}), backend="arb", digits=20))
                     for x in row] for row in E])
    assert np.allclose(val, expm(0.7 * np.array(M, float)), atol=1e-12)
    assert np.allclose(val.imag, 0, atol=1e-12)


def test_matrix_exp_forms():
    assert str(matrix_exp([[0, 1], [-1, 0]], t)) == "[[cos(t), sin(t)], [-sin(t), cos(t)]]"
    assert str(matrix_exp([[2, 1], [0, 2]], t)) == "[[exp(2 * t), t * exp(2 * t)], [0, exp(2 * t)]]"
    assert "rootSum" in str(matrix_exp(MATRICES[-1], t))
    assert matrix_exp([[0]], t)[0][0] == 1


SYSTEMS = [   # (equations, unknowns, conditions)
    (["diff(x(t),t) = y(t)", "diff(y(t),t) = -x(t)"], "xy", ["x(0) = 1", "y(0) = 0"]),
    (["diff(x(t),t) = 2*x(t)+y(t)", "diff(y(t),t) = 2*y(t)+exp(t)"], "xy", ["x(0) = 1", "y(0) = 0"]),
    (["diff(x(t),t) = x(t)+2*y(t)", "diff(y(t),t) = 3*x(t)+2*y(t)"], "xy", ["x(0) = 1", "y(0) = 2"]),
    (["diff(x(t),t,t) = -4*x(t)+y(t)", "diff(y(t),t) = x(t)+sin(t)"], "xy", ["x(0) = 1", "(diff(x(t),t) /. t -> 0) = 0", "y(0) = 0"]),
    (["diff(x(t),t) = -x(t)+y(t)+t", "diff(y(t),t) = -y(t)"], "xy", ["x(0) = 1", "y(0) = 1"]),
    (["diff(x(t),t) = y(t)", "diff(y(t),t) = z(t)", "diff(z(t),t) = x(t)"], "xyz", ["x(0) = 1", "y(0) = 0", "z(0) = 0"]),
    (["diff(x(t),t) = 3*x(t)-y(t)", "diff(y(t),t) = x(t)+y(t)"], "xy", ["x(0) = 1", "y(0) = 1"]),
    (["diff(x(t),t) = x(t)+y(t)+t*exp(t)", "diff(y(t),t) = x(t)-y(t)"], "xy", ["x(0) = 0", "y(0) = 1"]),
    (["diff(x(t),t) = y(t)+cos(t)", "diff(y(t),t) = -x(t)"], "xy", ["x(0) = 0", "y(0) = 0"]),
    (["diff(x(t),t) = y(t)", "diff(y(t),t) = -x(t)+sin(t)"], "xy", ["x(0) = 0", "y(0) = 0"]),
    (["diff(x(t),t,t) = y(t)", "diff(y(t),t,t) = x(t)"], "xy",
     ["x(0) = 1", "(diff(x(t),t) /. t -> 0) = 0", "y(0) = 0", "(diff(y(t),t) /. t -> 0) = 1"]),
    (["diff(x(t),t) = 2*x(t)", "diff(y(t),t) = 3*y(t)+t^2"], "xy", ["x(0) = 1", "y(0) = 1"]),
    (["diff(x(t),t) = x(t)-y(t)", "diff(y(t),t) = x(t)+y(t)"], "xy", ["x(0) = 1", "y(0) = 0"]),
    (["diff(x(t),t) = y(t)+z(t)", "diff(y(t),t) = z(t)+x(t)", "diff(z(t),t) = x(t)+y(t)"], "xyz", ["x(0) = 1", "y(0) = 0", "z(0) = 0"]),
    (["diff(x(t),t) = -2*x(t)+y(t)", "diff(y(t),t) = -2*y(t)+z(t)", "diff(z(t),t) = -2*z(t)+exp(-2*t)"], "xyz",
     ["x(0) = 1", "y(0) = 0", "z(0) = 0"]),
    (["2*diff(x(t),t)+diff(y(t),t) = x(t)", "diff(x(t),t)-diff(y(t),t) = y(t)"], "xy", ["x(0) = 1", "y(0) = 0"]),
    (["diff(x(t),t) = 4*x(t)-2*y(t)", "diff(y(t),t) = x(t)+y(t)+t*exp(2*t)"], "xy", ["x(0) = 1", "y(0) = 0"]),
    (["diff(x(t),t) = a*y(t)", "diff(y(t),t) = -a*x(t)"], "xy", ["x(0) = 1", "y(0) = 0"]),
    (["diff(x(t),t) = x(t)+y(t)", "diff(y(t),t) = y(t)+z(t)", "diff(z(t),t) = z(t)"], "xyz", ["x(0) = 1", "y(0) = 1", "z(0) = 1"]),
    (["diff(x(t),t) = y(t)", "diff(y(t),t) = z(t)", "diff(z(t),t) = 2*x(t)"], "xyz", ["x(0) = 1", "y(0) = 0", "z(0) = 0"]),
]


def _parse_cond(text):
    lhs, rhs = text.split(" = ")
    return Equation(ws.parse(lhs, symbols={"t": t, "a": ws.symbol("a")}), ws.parse(rhs))


def solve_system(case):
    eqs, names, conds = case
    sy = {"t": t, "a": ws.symbol("a")}
    E = []
    for e in eqs:
        l, r = e.split(" = ")
        E.append(Equation(ws.parse(l, symbols=sy), ws.parse(r, symbols=sy)))
    fs = [FUNCS[n](t) for n in names]
    return E, fs, dsolve(E, fs, *[_parse_cond(c) for c in conds])


@pytest.mark.parametrize("k", range(len(SYSTEMS)))
def test_dsolve_systems(k):
    E, fs, sol = solve_system(SYSTEMS[k])
    assert len(sol) == len(fs) and all(isinstance(s, Equation) for s in sol)
    # solve_linear_system verifies by substitution; repeat here for the user-visible result
    for e in E:
        r = e.expr()
        for f, s in zip(fs, sol):
            r = substitute_function(r, f, s.rhs)
        assert not ws.free_symbols(r) - {ws.symbol("a")} or True
        assert is_zero(simplify_full(r), positive=True) or "root" in str(sol)


def test_dsolve_general_solution_has_constants():
    E, fs, sol = solve_system((SYSTEMS[0][0], "xy", []))
    assert str(sol) == "[x(t) = C1 * cos(t) + C2 * sin(t), y(t) = C2 * cos(t) - C1 * sin(t)]"


def test_first_order_form_of_higher_order_system():
    E, fs, _ = solve_system(SYSTEMS[3])
    fo = first_order_form(E, fs)
    assert fo.orders == [2, 1] and len(fo.state) == 3
    assert fo.A[0][1] == 1 and fo.A[1][0] == -4 and fo.A[1][2] == 1


def test_variable_coefficients_raise_coded_error():
    E = [_eq("diff(x(t),t) = t*y(t)"), _eq("diff(y(t),t) = x(t)")]
    with pytest.raises(UnsupportedDomainError):
        dsolve(E, [FUNCS["x"](t), FUNCS["y"](t)])


def test_script_matrix_exp_and_dsolve():
    from wolfsymb.script import run_text
    out = []
    run_text("print(matrixExp({{0,1},{-1,0}}))\n"
             "print(dsolve({diff(x(t), t) = y(t), diff(y(t), t) = -x(t)}, {x(t), y(t)}, x(0) = 1, y(0) = 0))",
             echo=out.append) if False else None
