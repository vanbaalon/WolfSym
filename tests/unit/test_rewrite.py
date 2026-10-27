"""The C++ rewriting engine and its Python layer (core plan C9, part 1)."""

import io

import pytest

import wolfsymb as w
from wolfsymb import errors
from wolfsymb.rewrite import (Rule, blank, call, match_q, matches, rewrite, rewrite_fixpoint, seq, seq0, when)
from wolfsymb.script import ScriptError, run_text

x, y, z = w.symbols("x y z")
sin, cos, exp = w.sin, w.cos, w.exp


def run(text):
    out = io.StringIO()
    it = run_text(text, out=out)
    return it, out.getvalue()


def test_ac_matching_several_solutions():
    a, b = blank("a"), blank("b")
    ms = matches(a + b, x + y + z)
    assert len(ms) == 3
    assert all(m["a"] + m["b"] == x + y + z for m in ms)
    assert len({m["a"] for m in ms}) == 3
    assert len(matches(a * b, x * y)) == 2
    assert matches(a * b, x + y) == []
    assert len(matches(a + b + blank("c"), x + y + z)) == 6


def test_sequence_blanks():
    xs, ys = seq("xs"), seq("ys")
    f = w.function("f", 3)
    ms = matches(call(f, xs, blank("last")), f(1, 2, 3))
    assert [len(m["xs"]) for m in ms] == [2] and ms[0]["last"] == 3
    # zero or more, shortest first, all splits
    ms = matches(call(f, seq0("p"), seq0("q")), f(1, 2, 3))
    assert [len(m["p"]) for m in ms] == [0, 1, 2, 3]
    # a named head with a sequence matches any arity
    g1, g2 = w.function("g", 1), w.function("g", 2)
    assert match_q(call("g", xs), g1(x)) and match_q(call("g", xs), g2(x, y))
    # sequences in sums
    ms = matches(blank("a") + seq("rest"), x + y + z)
    assert len(ms) == 3 and all(len(m["rest"]) == 2 for m in ms)
    assert len(matches(seq("p") + seq("q"), x + y + z)) == 6
    ms = matches(blank("a") + blank("b") + seq0("rest"), x + y)
    assert len(ms) == 2 and ms[0]["rest"] == []


def test_repeated_variables_and_conditions():
    v = blank("v")
    h = w.function("h", 2)
    assert len(matches(call(h, v, v), h(x, x))) == 1
    assert matches(call(h, v, v), h(x, y)) == []
    assert len(matches(call(h, v, v), h(sin(x + y), sin(y + x)))) == 1
    assert len(matches(v * call("sin", v), x * sin(x))) == 1
    assert matches(v * call("sin", v), x * sin(y)) == []
    p = when(blank("a") + blank("b"), lambda m: m["a"] != x)
    assert len(matches(p, x + y + z)) == 2
    assert len(matches(p, x + y + z, limit=1)) == 1


def test_typed_blanks():
    f = w.function("f", 1)

    def check(t, e):
        return len(matches(call(f, blank("n", type=t)), f(e)))
    xp = w.symbol("xp", positive=True)
    half = w.rational(1, 2)
    assert check("integer", w.number(3)) == 1 and check("integer", half) == 0
    assert check("rational", half) == 1 and check("rational", x) == 0
    assert check("positive", xp) == 1 and check("positive", x) == 0
    assert check("negative", w.number(-2)) == 1 and check("nonzero", w.number(0)) == 0
    assert check("symbol", x) == 1 and check("symbol", sin(x)) == 0
    assert len(matches(call(f, blank("n", head="sin")), f(sin(x)))) == 1
    assert matches(call(f, blank("n", head="sin")), f(cos(x))) == []
    assert len(matches(call(f, blank("n", kind="add")), f(x + 1))) == 1
    assert len(matches(call(f, blank("n", test=lambda e: e == y)), f(y))) == 1
    with pytest.raises(ValueError):
        matches(call(f, blank("n", type="bogus")), f(x))


def test_rewrite_is_replace_all():
    a = blank("a")
    r = Rule(call("sin", a) ** 2, 1 - call("cos", a) ** 2)
    assert rewrite(sin(x) ** 2 + sin(y) ** 2 + 5, [r]) == 7 - cos(x) ** 2 - cos(y) ** 2
    assert rewrite(w.function("h", 2)(sin(x) ** 2, y), [r]) == w.function("h", 2)(1 - cos(x) ** 2, y)
    # first rule wins; the result is not searched again
    r1 = Rule(blank("u", type="symbol"), w.number(1))
    r2 = Rule(blank("u", type="symbol"), w.number(2))
    assert rewrite(x, [r1, r2]) == 1
    # expression-built patterns with variables
    r3 = Rule(sin(x) ** 2 + cos(x) ** 2, w.number(1), variables=["x"])
    assert rewrite(sin(y + z) ** 2 + cos(y + z) ** 2, [r3]) == 1
    # sequence splice and callable rhs
    f3, q2 = w.function("pp", 3), w.function("qq", 2)
    r4 = Rule(call(f3, blank("a"), seq("rest")), call(q2, seq("rest")))
    assert rewrite(f3(x, y, 7), [r4]) == q2(y, 7)
    r5 = Rule(call("exp", blank("a", type="integer")), lambda b: b["a"] + 1)
    assert rewrite(exp(w.number(3)) + exp(x), [r5]) == 4 + exp(x)
    # a failing condition tries the next match
    seen = []
    r6 = Rule(blank("a") + blank("b"), call("pick", blank("a")), cond=lambda m: seen.append(m["a"]) or m["a"] == y)
    assert rewrite(x + y + z, [r6]) == w.function("pick", 1)(y) and len(seen) == 2


def test_fixpoint_termination_cycle_and_budget():
    cnt = w.function("cnt", 1)
    n = blank("n", type="integer")
    down = Rule(call("cnt", n), call("cnt", n - 1) + 1, cond=lambda m: int(m["n"]) > 0)
    stats = {}
    assert rewrite_fixpoint(cnt(5), [down], stats=stats) == cnt(0) + 5
    assert stats["applications"] == 5
    assert rewrite(cnt(5), [down]) == cnt(4) + 1
    a = blank("a")
    s2c = Rule(call("sin", a) ** 2, 1 - call("cos", a) ** 2)
    c2s = Rule(call("cos", a) ** 2, 1 - call("sin", a) ** 2)
    with pytest.raises(errors.ReplacementLimitError) as ei:
        rewrite_fixpoint(sin(x) ** 2, [s2c, c2s])
    assert ei.value.code == "E_REPLACE_LIMIT" and "cycle" in str(ei.value)
    assert rewrite_fixpoint(sin(x) ** 2, [s2c]) == 1 - cos(x) ** 2
    up = Rule(call("up", n), call("up", n + 1))
    with pytest.raises(errors.ReplacementLimitError) as ei:
        rewrite_fixpoint(w.function("up", 1)(0), [up], max_steps=40)
    assert "40" in str(ei.value)


# Cases shared with patterns.py: the script's `e /. rule` (patterns.py) against `rewrite(e, rule)` (C++).
SHARED = [
    ("sin(a)^2 + sin(b)^2", "sin(?t)^2 -> 1 - cos(t)^2"),
    ("f(a, b, c)", "f(?x, ?y, ?z) -> g(z, y, x)"),
    ("f(a, b, c)", "f(?x, ?r...) -> h(x, r)"),
    ("f(a, a)", "f(?x, ?x) -> k(x)"),
    ("f(a, b)", "f(?x, ?x) -> k(x)"),
    ("a + b + c", "a + ?r -> r"),
    ("a*b*c", "a*?r -> r"),
    ("exp(x) + exp(2*y)", "exp(?t) -> t"),
    ("f(g(1), g(2))", "g(?n) -> n + 1"),
    ("f(x, y)", "x -> 7"),
    ("cos(x)^2 + sin(x)^2", "sin(?t)^2 -> 1 - cos(t)^2"),
    ("f(a, b, c, d)", "f(?x..., ?y) -> m(y)"),
]


@pytest.mark.parametrize("expr,rule", SHARED)
def test_agrees_with_patterns_py(expr, rule):
    it, out = run(f"r := {rule}\nA := {expr}\nlhs := A /. r\nrhs := rewrite(A, r)\ncheck(lhs = rhs)\n")
    # check() raises on failure; also compare the values directly
    assert it.lookup("lhs", it.env) == it.lookup("rhs", it.env)


def test_script_functions():
    it, out = run("""
r1 := sin(?t)^2 -> 1 - cos(t)^2
r2 := cos(?t)^2 -> 1 - sin(t)^2
check(rewrite(sin(x)^2, r1) = 1 - cos(x)^2)
check(rewrite(sin(x)^2 + cos(y)^2, {r1, r2}) = 2 - cos(x)^2 - sin(y)^2)
check(rewriteFixpoint(sin(x)^2, {r1}) = 1 - cos(x)^2)
check(rewrite(f(1), 1 -> 2) = f(2))
""")
    with pytest.raises(ScriptError, match="cycle") as ei:
        run("r1 := sin(?t)^2 -> 1 - cos(t)^2\nr2 := cos(?t)^2 -> 1 - sin(t)^2\nrewriteFixpoint(sin(x)^2, {r1, r2})\n")
    assert ei.value.code == "E_REPLACE_LIMIT"
