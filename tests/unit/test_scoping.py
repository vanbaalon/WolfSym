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


def test_isolated_definitions_import_snapshots():
    it, out = run("""m := 2
g := 10
T(v) := m v^2 / 2 @ uses(m)
E(v, h) := T(v) + m g h @ uses(T, m, g)
F(x) := x^2 + c @ isolated
c := 5
check(T(3) = 9)
check(E(1, 1) = 21)
m := 100
check(T(3) = 9)
fF := F(1)
""")
    assert it.failed == [] and it.passed == 3, out
    assert str(it.env["fF"]) == "c + 1"          # c is a symbol inside F, not the global 5


def test_imported_functions_bring_their_dependencies():
    it, out = run("""k := 3
h(x) := k x
g(x) := h(x) + 1
f(x) := g(x)^2 @ uses(g)
check(f(1) = 16)
k := 100
h(x) := 0
check(g(1) = 1)
check(f(1) = 16)
d := deps(f)
check(length(part(d, 2)) = 2)
""")
    assert it.failed == [] and it.passed == 4, out
    assert [str(x) for x in it.env["d"][0]] == ["g"] and set(it.env["d"][1]) == {"g.h", "g.h.k"}


def test_isolated_recursion_blocks_and_warnings():
    it, out = run("""fact(0) := 1 @ isolated
fact(n) := n fact(n - 1) @ isolated
check(fact(5) = 120)
q := 7
p(x) := x + q @ isolated
r := block(local(z := 2), w(y) := y + z @ uses(z), w(1))
check(r = 3)
a := series[x -> 0](exp(x)) @ need(order(2))
""")
    assert it.failed == [] and it.passed == 2, out
    assert any("p does not import q" in w for w in it.warnings)
    assert "O(x^3)" in str(it.env["a"])          # attributes of := reach its right side


def test_uses_of_an_undefined_name_is_an_error():
    import pytest
    from wolfsymb.script import ScriptError
    with pytest.raises(ScriptError, match="not defined"):
        run("f(x) := x + zz @ uses(zz)\n")


def test_clash_warnings_and_names_report():
    it, out = run("""eq := x^2 + 1
x := 3
a := 2
f(y) := a y
a := 5
f2(y) := y + c
c := 4
""")
    assert any("x is a symbol in eq (line 1)" in w for w in it.warnings)
    assert any("f (line 4) reads a when called" in w for w in it.warnings)
    assert not any("f2" in w for w in it.warnings)       # a forward reference is ordinary style
    report = it.names_report()
    assert "f2" in report and "function" in report


def test_strict_mode():
    import pytest
    from wolfsymb.script import ScriptError
    with pytest.raises(ScriptError, match="strict: f must declare"):
        run("# strict\nf(x) := x^2\n")
    with pytest.raises(ScriptError, match="strict: x is a symbol in eq"):
        run("# strict\neq := x^2\nx := 3\n")
    it, out = run("# strict\nm := 2\nT(v) := m v^2 / 2 @ uses(m)\ncheck(T(2) = 4)\n")
    assert it.failed == [] and it.passed == 1, out
