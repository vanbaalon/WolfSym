"""Name protection in scripts (docs plan-scoping): variable positions, isolated definitions."""

import io

from wolfsymb.script import run_text


def run(src):
    out = io.StringIO()
    it = run_text(src, out=out)
    return it, out.getvalue()


def test_variable_positions_mean_the_symbol():
    it, out = run("""eq := x^2 + y
ref := 2 x
x := 3
check(diff(eq, x) = ref)
check((eq /. x -> 1) = y + 1)
check(coefficient(eq, x, 2) = 1)
sols := solve(eq = y + 4, x)
check(length(sols) = 2)
vars := {u, v}
check(diff(u v, vars) = {v, u})
w := r
check(diff(w^2, w) = 2 r)
n := 2
check(diff(t^3, t, n) = 6 t)
""")
    assert it.failed == [] and it.passed == 7, out
    assert sum("x has the value 3" in w for w in it.warnings) == 4


def test_existing_scoping_rules():
    it, out = run("""x := 3
check(integrate[x : 0..1](x^2) = 1/3)
check(table[x : 1..2](x) = {1, 2})
g := x |-> x + 1
check(g(10) = 11)
eq := z^2 + 1
z := 5
check(eq /. z -> 2 = 5)
y := 7
f(y) := y^2
check(f(2) = 4)
""")
    assert it.failed == [] and it.passed == 5, out
