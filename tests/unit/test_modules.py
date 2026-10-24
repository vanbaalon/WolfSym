"""Script modules, run independence (scoping plan S4), dynamic Block and --isolate (S5)."""

import io

import pytest

from wolfsymb.convert import convert_text
from wolfsymb.script import ScriptError, run_script, run_text

MECH = """
"Classical mechanics helpers."
m := 2
T(v) := m v^2 / 2
E(v, x) := T(v) + k x^2 / 2
k := 5
hidden := 42
Osc := class(fields(w), period := 2 pi / w)
check(T(1) = 1)
export(T, E, Osc, m)
"""


def run(src, **kw):
    return run_text(src, out=io.StringIO(), **kw)


@pytest.fixture
def mech(tmp_path):
    (tmp_path / "mech.ws").write_text(MECH)
    return tmp_path


def test_module_namespace_and_selective_import(mech):
    (mech / "main.ws").write_text("""
mech := module("mech.ws")
a := mech::T(3)
b := mech::E(1, 1)
c := mech::Osc(w := 2)::period
import("mech.ws", T)
d := T(4)
e := hidden
m := 100
check(T(1) = 1)
names := members(mech)
""")
    it = run_script(str(mech / "main.ws"), out=io.StringIO())
    assert it.failed == [] and it.passed == 1
    assert (str(it.env["a"]), str(it.env["b"]), str(it.env["c"]), str(it.env["d"])) == ("9", "7/2", "pi", "16")
    assert str(it.env["e"]) == "hidden"                      # module names never leak
    assert [str(n) for n in it.env["names"]] == ["E", "Osc", "T", "m"]


def test_module_errors(mech):
    (mech / "bad.ws").write_text("check(1 = 2)\n")
    (mech / "a.ws").write_text('import("b.ws")\n')
    (mech / "b.ws").write_text('import("a.ws")\n')
    with pytest.raises(ScriptError, match="check"):
        run(f'import("{mech}/bad.ws")')
    with pytest.raises(ScriptError, match="does not export hidden"):
        run(f'mech := module("{mech}/mech.ws")\nmech::hidden')
    with pytest.raises(ScriptError, match="not found"):
        run('module("no-such-file.ws")')
    with pytest.raises(ScriptError, match="circular import: a.ws -> b.ws -> a.ws"):
        run_script(str(mech / "a.ws"), out=io.StringIO())


def test_runs_in_one_process_are_independent():
    run("F(x) := x^2\nG := class(fields(a), m := a)\nassume(r > 0)\nindexRange(3)\ne := Hd(1)")
    it = run("y := F(t)\nz := G(2)\nw := {1, 2}\ns := w[i] w[i]\ne := Hd(1, 2)")
    assert str(it.env["y"]) == "F(t)" and str(it.env["z"]) == "G(2)"      # nothing from the first run
    assert str(it.env["s"]) == "5" and str(it.env["e"]) == "Hd(1, 2)"     # heads by (name, arity)


def test_dynamic_block_rebinds_globals_while_the_body_runs():
    it = run("""
a := 1
f(x) := a x
r1 := dynamicBlock(local(a := 5), f(2))
r2 := block(local(a := 5), f(2))
r3 := dynamicBlock(local(a), f(2))
r4 := dynamicBlock(local(t := 3), t := t + 1, t)
check(r1 = 10)
check(r2 = 2)
check(r4 = 4)
check(f(2) = 2)
""")
    assert it.failed == [] and str(it.env["r3"]) == "2 * a" and "t" not in it.env
    with pytest.raises(ScriptError):
        run("a := 1\nf(x) := a x\ndynamicBlock(local(a := 5), undefinedCall(1, 2, 3)[[1]])\n")
    it = run("a := 1\nf(x) := a x\nr := 0\n")
    try:
        it.run("dynamicBlock(local(a := 5), check(f(1) = 5), 1 / 0)")
    except Exception:  # noqa: BLE001 - the binding is restored after an error
        pass
    assert str(it.env["a"]) == "1"


NB = """m = 2

T[v_] := m v^2/2

fac[n_] := n fac[n - 1]

fac[0] = 1

g[x_] := T[x] + c x + fac[3]

h[x_] := k x

k = 3

a = 1

p[x_] := a x

a = 5

q[x_] := Block[{a = 7}, p[x]]

w[x_] := p[x] + 1

r = {T[2], g[1], h[1], p[1], q[1], w[1]}
"""


def test_converter_maps_block_to_dynamic_block():
    ws = convert_text("f[x_] := Block[{a = 7}, p[x]]\ng[x_] := Module[{t = 1}, t + x]\n")
    assert "dynamicBlock(local(a := 7), p(x))" in ws and "block(local(t := 1), t + x)" in ws


def test_isolate_declares_imports_only_where_the_meaning_is_kept():
    ws = convert_text(NB, isolate=True)
    lines = {l.split(" :=")[0]: l for l in ws.splitlines() if ":=" in l}
    assert lines["T(v)"].endswith("@ uses(m)")
    assert lines["g(x)"].endswith("@ uses(T, fac)")                 # fac(0) := 1 comes before g
    assert "late-binding: k" in lines["h(x)"] and "late-binding: a" in lines["p(x)"]
    assert "dynamic scoping" in lines["q(x)"] and lines["w(x)"].endswith("@ uses(p)")
    iso = run(ws, echo=False).env["r"]
    plain = run(convert_text(NB), echo=False).env["r"]
    assert [str(v) for v in iso] == [str(v) for v in plain] == ["4", "c + 7", "3", "5", "7", "6"]
