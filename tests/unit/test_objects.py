"""Native objects in scripts (scoping plan S6): classes, immutable objects, exact caches, `::`, `with`."""

import dataclasses
import io

import pytest

import wolfsymb as w
from wolfsymb.script import ScriptError, run_text

PAIR = """
Pair := class("Two numbers.",
  fields(a, b := 1),
  require(b != 0, "b must not be zero"),
  ratio := a / b,
  scaled(k) := k * ratio,
  alias(quotient, ratio, deprecated),
  show := stringJoin("Pair(", toString(a), ", ", toString(b), ")"))
"""

CHAIN = """
helper(x) := x^2 + 1
secret := 99
Chain := class("A chain with expensive parts.",
  fields(n, h := 1/2, maxN := 4),
  slow := sum[k : 1 .. n](k^2),
  fine := h * slow,
  table := helper(maxN) @ uses(helper),
  leak := secret + n,
  call(z) := z * n,
  sub := Chain(n := n + 1, h := h),
  loop := loop + 1)
c := Chain(n := 3)
"""


def run(src):
    out = io.StringIO()
    it = run_text(src, out=out)
    return it, out.getvalue()


def test_members_methods_uniform_calls_and_display():
    it, out = run(PAIR + """
p := Pair(a := 3, b := 4)
check(p::ratio = 3/4)
check(p::scaled(2) = 3/2)
check(ratio(p) = 3/4)
check(scaled(p, 4) = 3)
check(Pair(3, 4) = p)
check(Pair(3) = Pair(a := 3, b := 1))
""")
    assert it.failed == [] and it.passed == 6, out
    p = it.env["p"]
    assert str(p) == "Pair(3, 4)" and it.env["Pair"].name == "Pair"


def test_with_keeps_exactly_the_caches_that_do_not_depend_on_changed_fields():
    it, out = run(CHAIN + """
c::slow
c::fine
c::table
c(10)
d := c with (h := 1/3)
e := c with (maxN := 5)
""")
    c, d, e = it.env["c"], it.env["d"], it.env["e"]
    assert set(c.cached_members()) == {"slow", "fine", "table", "call(10)"}
    assert set(d.cached_members()) == {"slow", "table", "call(10)"}        # fine reads h
    assert set(e.cached_members()) == {"slow", "fine", "call(10)"}         # table reads maxN
    assert c.cls.deps["fine"] == {"h", "n"} and c.cls.deps["sub"] == {"n", "h"} and c.cls.deps["table"] == {"maxN"}
    it.run("check(e::table = 26)\ncheck(d::fine = 14/3)\n")
    assert it.failed == [], out


def test_objects_are_immutable_values_sharing_one_memo():
    it, _ = run(CHAIN + "c::slow\nc2 := Chain(n := 3)\n")
    c, c2 = it.env["c"], it.env["c2"]
    assert c == c2 and hash(c) == hash(c2) and c.cache is c2.cache and "slow" in c2.cached_members()
    with pytest.raises(ScriptError, match="immutable"):
        it.run('Bad := class(fields(n), m := block(n := 2, n))\nBad(n := 1)::m')


def test_members_are_isolated_with_imports_and_sub_objects():
    it, out = run(CHAIN + "x := c::leak\ny := c::table\nz := c::sub::slow\n")
    assert str(it.env["x"]) == "secret + 3"                       # not imported: the symbol
    assert it.env["y"] == 17 and it.env["z"] == 30                  # imported helper; Chain(n := 4)
    assert any("does not import secret" in m for m in it.warnings)


def test_aliases_callables_errors_and_cycles():
    it, _ = run(PAIR + CHAIN + "p := Pair(a := 1, b := 2)\nq := p::quotient\nv := c(10)\n")
    assert it.env["q"] == w.rational(1, 2) and it.env["v"] == 30
    assert any("deprecated" in m for m in it.warnings)
    for bad, msg in [("c::loop", "depends on itself"), ("Chain(h := 1)", "needs the field n"),
                     ("Chain(n := 1, zz := 2)", "no field zz"), ("c with (zz := 1)", "no field zz"),
                     ("c::nothing", "no member nothing"), ("Pair(a := 1, b := 0)", "b must not be zero"),
                     ("p(1)", "not callable")]:
        with pytest.raises(ScriptError, match=msg):
            it.run(bad)


def test_introspection():
    it, _ = run(PAIR + "p := Pair(a := 3, b := 4)\np::scaled(2)\nf := fields(p)\nm := members(Pair)\n"
                       "d := deps(p::scaled)\ncc := cached(p)\nh := help(Pair)\n")
    assert w.api.to_text(it.env["f"][0][1]) == "3" and [str(x) for x in it.env["m"]] == ["ratio", "scaled", "show"]
    assert [str(x) for x in it.env["d"]] == ["a", "b"] and it.env["cc"] == ["ratio", "scaled(2)"]
    assert "Two numbers." in it.env["h"] and "scaled(k)" in it.env["h"]


def test_save_and_load_restore_fields_and_caches(tmp_path):
    path = tmp_path / "pair.json"
    it, _ = run(PAIR + f'p := Pair(a := 3, b := 4)\np::scaled(2)\nsave(p, "{path}")\n')
    it2, out = run(PAIR + f'r := load("{path}")\ncheck(r::ratio = 3/4)\n')
    assert it2.failed == [], out
    assert set(it2.env["r"].cached_members()) >= {"scaled(2)"}       # restored, not recomputed
    it3, _ = run(PAIR.replace("ratio := a / b", "ratio := b / a") + f'r := load("{path}")\n')
    assert it3.env["r"].cached_members() == [] and any("changed" in m for m in it3.warnings)


def test_python_access_and_script_classes():
    it, _ = run(PAIR + "p := Pair(a := 3, b := 4)\n")
    p, Pair = it.env["p"], it.env["Pair"]
    assert p.ratio == w.rational(3, 4) and p.scaled(4) == 3 and p.a == 3
    assert p.with_(b=2).ratio == w.rational(3, 2) and Pair(5, b=2).ratio == w.rational(5, 2)

    @w.script_class
    @dataclasses.dataclass(frozen=True)
    class Point:
        x: object
        y: object

        def norm2(self):
            return self.x ** 2 + self.y ** 2

    it, out = run("P := Point(x := 3, y := 4)\ncheck(P::norm2() = 25)\nQ := P with (y := 0)\ncheck(Q::y = 0)\n")
    assert it.failed == [] and it.passed == 2, out


def test_member_syntax_round_trips():
    from wolfsymb import _core
    for s in ["sol::Omega", "sol::Psi(1, 2) + 3", "f(x)::y", "a::b::c(2)", "sol2 := sol with (maxN := 60, h := 1 / 2)"]:
        obj = _core.facet_convert(s, "surface", "object")
        assert _core.facet_convert(obj, "object", "surface") == s
