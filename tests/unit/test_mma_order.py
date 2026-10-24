"""Parts of sums and products in Mathematica's canonical order (converted notebooks use e[[k]], First,
Last, ...). Expected orders measured with Mathematica 14 (List @@ expr)."""

import io

import pytest

import wolfsymb as w
from wolfsymb.convert import convert_text
from wolfsymb.script import _mma_args, run_text

CASES = [
    ("1 + x + x^2", ["1", "x", "x^2"]),
    ("x^2*y + 3*x*y^2 + z", ["x^2*y", "3*x*y^2", "z"]),
    ("x^3 + x*y + y^2 + y + x", ["x", "x^3", "y", "x*y", "y^2"]),
    ("a + b*x + c*x^2 + x^3", ["a", "b*x", "c*x^2", "x^3"]),
    ("2*x + sqrt(x) + x^(3/2) + 1/x", ["x^(-1)", "Sqrt[x]", "2*x", "x^(3/2)"]),
    ("A + a + B + b", ["a", "A", "b", "B"]),
    ("x*y*z + x^2 + z^3 + y^2*z", ["x^2", "x*y*z", "y^2*z", "z^3"]),
    ("sin(x) + x^2 + x + exp(x) + log(x)", ["E^x", "x", "x^2", "Log[x]", "Sin[x]"]),
    ("f(x) + g(y) + x + f(a)", ["x", "f[a]", "f[x]", "g[y]"]),
    ("x1 + x2 + x10 + y1", ["x1", "x10", "x2", "y1"]),
    ("2*x*y^3", ["2", "x", "y^3"]),
]


@pytest.mark.parametrize("src,want", CASES)
def test_mathematica_order_of_parts(src, want):
    got = [w.from_mathematica(m) for m in want]
    assert _mma_args(w.parse(src)) == got


def test_converted_part_first_last_map():
    nb = "e = 1 + x + x^2\n\nf1 = e[[2]]\n\nf2 = First[e]\n\nf3 = Last[x^2 y + 3 x y^2 + z]\n\nf4 = Map[Sqrt, a + b^2]\n"
    it = run_text(convert_text(nb), out=io.StringIO())
    assert [str(it.env[k]) for k in ["f1", "f2", "f3", "f4"]] == ["x", "1", "z", "sqrt(a) + sqrt(b^2)"]


@pytest.mark.parametrize("src,want", [
    ("b := abs(N({3, -4}))", "{3.0000000000000000000, 4.0000000000000000000}"),   # projections of numbers, listable
    ("c := f(6, true)", "f(6, true)"),                                             # booleans in symbolic calls
    ("s := solve(x + y = 3 && x - y = 1, {x, y})", "{{x -> 2, y -> 1}}"),         # && of equations: a system
    ("l := lim[x(1) -> 0](sin(x(1)) / x(1))", "1"),                                # an expression as the variable
    ("t := normal(series[G(N) -> 0](exp(G(N))) @ need(order(2)))", "G(N)^2 / 2 + G(N) + 1"),
    ("n := normal(series[q1 -> 0](series[q0 -> 0](1 / (1 - q0 - q1)) @ need(order(1))) @ need(order(1)))",
     "q1 * (2 * q0 + 1) + q0 + 1"),                                                # series of a series (as Mathematica)
    ("sc := seriesCoefficient({1 / (1 - q), 1 / (1 - q^2), exp(q)}, {q, 0, 2})", "{1, 1, 1/2}"),
    ("m := cases({G(1, 2), H(3), {G(4)}}, G(?a...), {1, inf})", "{G(1, 2), G(4)}"),
    ("r := {G(1, 2), H(3)} /. G(?a, ?b) -> a + b", "{3, H(3)}"),
])
def test_generic_notebook_fixes(src, want):
    from wolfsymb.script import _show
    it = run_text(src, out=io.StringIO())
    name = src.split(" :=")[0]
    assert _show(it.env[name]) == want


def test_anonymous_sequence_blanks_convert_and_need_not_agree():
    ws = convert_text("m = Cases[{G[1, 2], H[3]}, G[___], {1, Infinity}]\n\nk = MatchQ[F[1, 2, 3], F[__, 3]]\n")
    assert "G(?_...?)" in ws
    it = run_text(ws + "p := matchQ(F(1, 2, 3, 4), F(?_..., 3, ?_...))\n", out=io.StringIO())
    assert str(it.env["m"]) == "[G(1, 2)]" and it.env["p"] is True


def test_infinity_arithmetic_as_mathematica():
    from wolfsymb.api import Indeterminate, oo
    x = w.symbol("x")
    assert (2 * oo, -3 * oo, w.rational(1, 2) * oo) == (oo, -oo, oo)
    assert 0 * oo is Indeterminate and oo - oo is Indeterminate and x + oo is oo
    assert 5 / oo == 0 and oo ** -1 == 0 and (-oo) ** 3 is -oo and (-oo) ** 2 is oo
    assert w.to_mathematica(x * oo) == "DirectedInfinity[x]"
    it = run_text("a := 2 inf\nc := 1/inf\nd := lim[x -> 0](1/x^2) + 1\n", out=io.StringIO())
    assert [str(it.env[k]) for k in "acd"] == ["oo", "0", "oo"]
