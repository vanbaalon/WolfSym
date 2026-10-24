"""The .ws script language."""

import io
import subprocess
import sys

import pytest

import wolfsymb as ws
from wolfsymb.script import ScriptError, _statements, run_text


def run(text):
    out = io.StringIO()
    it = run_text(text, out=out)
    return it, out.getvalue()


def test_statements_and_continuation():
    st = _statements('a := 1 +\n  2\n# comment\nf(x) := x^2  # trailing\n"text # not a comment"\nlist(1,\n 2)\n')
    assert [s for _, s in st] == ["a := 1 + 2", "f(x) := x^2", '"text # not a comment"', "list(1, 2)"]
    assert [n for n, _ in st] == [1, 4, 5, 6]


def test_bindings_functions_and_checks():
    it, out = run('''
"Narration"
a := 3
f(x, y) := x^2 + y
sq := z |-> z^2
f(a, 1)
check(f(a, 1) = 10)
check(sq(a) = 9)
check(table[k : 1 .. 3](k^2) = list(1, 4, 9))
check(sum[k : 1 .. 4](k) = 10)
check(product[k : 1 .. 4](k) = factorial(4))
check(integrate[s : 0 .. 1](s^2) = 1/3)
check(diff(s^3, s, 2) = 6*s)
check(diff(s^3, s, 0) = s^3)
check(lim[s -> 0](sin(s)/s) = 1)
check((s^2 @ subst(s -> 3)) = 9)
check(1 = 2)
''')
    assert "Narration" in out and "  » f(a, 1)\n    10" in out
    assert it.passed == 10 and it.failed == ["check(1 = 2)"]


def test_substitution_binds_to_the_nearby_expression():
    # FacetIR's @ is the loosest operator; scripts mean e @ subst(...) to apply to e
    it, _ = run('''
e := u^2 + 1
v := e @ subst(u -> 2)
check(v = 5)
check(e @ subst(u -> 3) = 10)
w := e @ subst(u -> 1) * 10
check(w = 20)
g := s |-> e @ subst(u -> s)
check(g(4) = 17)
check(list(u -> e @ subst(u -> 0)) = list(u -> 1))
''')
    assert it.failed == [] and it.passed == 5


def test_functions_algebras_metrics_and_tensors():
    it, _ = run('''
check(A(r)^2 @ subst(A(r) -> r) = r^2)
check(diff[r](A(r)) @ subst(A(r) -> r^3) = 3*r^2)
osc := algebra(list(bd, b), list(comm(b, bd) = 1))
check(comm(b, bd^2) = 2*bd)
g := metric(diag(1, rr^2), list(rr, phi))
check(ricciScalar(g) = 0)
Ls := indexSpace("Ls", D)
indices(Ls, p, q)
S := tensorHead("S", list(Ls, Ls), symmetric(2))
check(S(p, q) = S(q, p))
check(solve(x^2 - 4 = 0, x) = list(list(x -> 2), list(x -> -2)))
check(dsolve(diff[x](y(x)) = y(x), y(x)) = C1*exp(x))
''')
    assert it.failed == [] and it.passed == 7


def test_errors_carry_the_line_number():
    with pytest.raises(ScriptError, match=r"<script>:3:"):
        run("a := 1\n\nb := undefinedThing(a, list(1))\n")
    with pytest.raises(ScriptError, match="cannot parse"):
        run("a := (1 +\n")
    with pytest.raises(ScriptError, match="inexact"):
        run("a := 0.5")
    # FacetIR §5.2 (2026-10-24): prefix minus binds below ^
    it, _ = run("check(-s^2 = -1*s^2)\ncheck((-s)^2 = s^2)")
    assert it.failed == []


def test_command_line_exit_codes(tmp_path):
    good, bad = tmp_path / "good.ws", tmp_path / "bad.ws"
    good.write_text("check(1 + 1 = 2)\n")
    bad.write_text("check(1 + 1 = 3)\n")
    ok = subprocess.run([sys.executable, "-m", "wolfsymb", str(good)], capture_output=True, text=True)
    assert ok.returncode == 0 and "1 checks passed" in ok.stdout
    fail = subprocess.run([sys.executable, "-m", "wolfsymb", "run", str(good), str(bad)], capture_output=True, text=True)
    assert fail.returncode == 1 and "1 FAILED" in fail.stdout


# ---------------------------------------------------------------- round 2: syntax and verbs

def test_juxtaposition_substitution_and_primes():
    it, _ = run('''
check(2 x^2 - 3x + 1 /. x -> 2 = 3)
check((a + b)(a - b) = a^2 - b^2)
e := u^2 + 1
check(e /. u -> 2 = 5)
g := s |-> e /. u -> s
check(g(3) = 10)
h := (p, q) |-> p q + 1
check(h(2, 3) = 7)
check(diff[x : 2](x^4) = 12 x^2)
check(y''(x) + y(x) /. y(x) -> sin(x) = 0)
nine := 9 // sqrt
check(nine = 3)
m, n := list(4, 5)
check(m n = 20)
''')
    assert it.failed == [] and it.passed == 9


def test_einstein_summation():
    it, _ = run('''
V := list(a1, a2, a3)
W := list(b1, b2, b3)
M := matrix(list(1, 2), list(3, 4))
check(V[i] W[i] = a1 b1 + a2 b2 + a3 b3)
C[i] := epsilon(i, j, k) V[j] W[k]
check(C = list(a2 b3 - a3 b2, a3 b1 - a1 b3, a1 b2 - a2 b1))
check(epsilon(i, j, k) epsilon(i, j, k) = 6)
P[i, j] := M[i, k] M[k, j]
check(P = list(list(7, 10), list(15, 22)))
"a dummy is summed per term, also inside a quotient:"
Q[i] := (V[i] W[j] W[j] - V[i]) / 2
check(Q[0] = (a1 (b1^2 + b2^2 + b3^2) - a1)/2)
tr := M[i, i]
check(tr = 5)
''')
    assert it.failed == [] and it.passed == 6
    with pytest.raises(ScriptError, match="occurs once"):
        run("V := list(1, 2)\nA := V[i] + 1\n")


def test_index_ranges_can_be_declared():
    it, _ = run('''
M := matrix(list(0, 1), list(3, 4), list(6, 7), list(9, 10))
A[i : 3] := M[i + 1, 0]
check(A = list(3, 6, 9))
indexRange(3, p)
B[p] := M[p + 1, 1]
check(B = list(4, 7, 10))
indexRange(2)
D[r, s] := delta(r, s)
check(D = list(list(1, 0), list(0, 1)))
''')
    assert it.failed == [] and it.passed == 3
    with pytest.raises(ScriptError, match="declared with 3 values but runs over 2"):
        run("M := list(1, 2)\nindexRange(3, i)\nA[i] := M[i]\n")
    with pytest.raises(ScriptError, match="range of index i is not known"):
        run("A[i] := i^2\n")
    with pytest.raises(ScriptError, match=r"<script>:1: index ranges start at 0"):
        run("A[i : 1 .. 3] := i\n")


def test_operators_solve_and_generated_relations():
    it, _ = run('''
D := op(f |-> diff[x](f))
X := op(f |-> x f)
check(apply(comm(D, X), g(x)) = g(x))
check(apply(D^2 + X, x^3) = 6 x + x^4)
check(solveFor(x^2 = 4, x) = list(2, -2))
check(solve(list(x + y = 3, x - y = 1), list(x, y)) = list(list(x -> 2, y -> 1)))
check(dsolve(y''(t) + w^2 y(t), y(t), y(0) = 1, y'(t) /. t -> 0 = 0) = cos(w t))
G := list(Ja, Jb, Jc)
su2 := algebra(G, table[i : 0 .. 2](table[j : i + 1 .. 2](comm(G[i], G[j]) = I sum[k : 0 .. 2](epsilon(i, j, k) G[k]))))
check(comm(Ja, Jb) = I Jc)
check(comm(Ja^2 + Jb^2 + Jc^2, Ja) = 0)
''')
    assert it.failed == [] and it.passed == 7


def test_trust_warnings_memoisation_and_report(tmp_path):
    it, out = run("check(sqrt(x)^2 = x)\ncomm := 3\nf(n) := n^2\nf(4)\nf(4)")
    assert it.passed == 1 and it.heuristic == 0
    assert any("hides the built-in" in w for w in it.warnings)
    assert it.env["f"].cache
    script = tmp_path / "r.ws"
    script.write_text('"Title text"\nx^2 + 1\ncheck(1 + 1 = 2)\n')
    run_ok = subprocess.run([sys.executable, "-m", "wolfsymb", "--md", str(script)], capture_output=True, text=True)
    assert run_ok.returncode == 0
    md = (tmp_path / "r.md").read_text()
    assert "Title text" in md and "x^{2} + 1" in md.replace(" ", " ") or "x^2" in md
    assert "✓" in md


def test_procedural_forms():
    it, _ = run('''
s := 0
do[i : 1 .. 10](s := s + i)
check(s = 55)
fib(0) := 0
fib(1) := 1
fib(n) := fib(n - 1) + fib(n - 2)
check(fib(20) = 6765)
fact(n) := block(local(r := 1), do[k : 1 .. n](r := r k), r)
check(fact(6) = 720)
check(r = r)
w := 1
while(w < 100, w := 2 w)
check(w = 128)
check(part(list(list(1, 2), list(3, 4)), 2, 1) = 3)
check(part(list(5, 6, 7), -1) = 7)
check(table[x : list(1, 2, 3)](x^2) = list(1, 4, 9))
''')
    assert it.failed == [] and it.passed == 8
    assert "r" not in it.env      # block locals do not leak
