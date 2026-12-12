"""Mathematica programs to WolfSymb scripts: the reader, the converter, pattern rules and the
Mathematica-style list library the converted scripts rely on."""

import io

import pytest

from wolfsymb.convert import convert_text
from wolfsymb.mathematica import MathematicaSyntaxError, parse_program
from wolfsymb.script import run_text


def show(t):
    if "atom" in t:
        return t["value"]
    return f"{t['head']}[{', '.join(show(a) for a in t['args'])}]"


@pytest.mark.parametrize("src,tree", [
    ("f[x_] := x^2", "SetDelayed[f[Pattern[x, Blank[]]], Power[x, 2]]"),
    ("e /. {x -> 1, y :> 2}", "ReplaceAll[e, List[Rule[x, 1], RuleDelayed[y, 2]]]"),
    ("m[[1, 2]]", "Part[m, 1, 2]"),
    ("f'[x] + #^2 &", "Function[Plus[Call[Call[Derivative[1], f], x], Power[Slot[1], 2]]]"),
    ("a - b c", "Plus[a, Times[-1, Times[b, c]]]"),
    ("x // N", "N[x]"),
    ("f @@ {a, b}", "Apply[f, List[a, b]]"),
    ("g[x_, y_: 1] := x + y", "SetDelayed[g[Pattern[x, Blank[]], Optional[Pattern[y, Blank[]], 1]], Plus[x, y]]"),
    ("\\[Alpha] + 2.5", "Plus[α, 2.5]"),
    ("v[[;;n]]", "Part[v, Span[1, n]]"),
    ("v[[2;;, 1]]", "Part[v, Span[2, All], 1]"),
    ("x =.", "Unset[x]"),
    ("MatchQ[p, {___Integer ..}]", "MatchQ[p, List[Repeated[BlankNullSequence[Integer]]]]"),
    ("a = b;;", "Silent[Set[a, b]]"),
])
def test_reader(src, tree):
    assert " ; ".join(show(t) for t in parse_program(src)) == tree


def test_reader_statements_and_errors():
    assert len(parse_program("x = 1; y = 2\nz = 3")) == 3
    assert show(parse_program("x = 1;")[0]) == "Silent[Set[x, 1]]"
    with pytest.raises(MathematicaSyntaxError):
        parse_program("f[x")


def test_converter_output():
    ws = convert_text("""f[x_] := x^2 + 3 x
g[n_] := g[n] = n g[n - 1]; g[0] = 1;
t = Table[f[i], {i, 1, 4}]
Module[{a = 1, b}, b = a + 1; b^2]
D[Sin[x]^2, {x, 2}] /. x -> Pi/4
y''[t] + y[t] == 0
c[n_][x_] := n x^2
Plot[Sin[x], {x, 0, 1}]
1.25 x - 2 y""")
    lines = [l for l in ws.splitlines() if not l.startswith("# Converted")]
    assert lines == [
        "f(x) := x^2 + 3 * x", "g(n) := setCase(g(n), n * g(n - 1))", "setCase(g(0), 1)", "t := table[i : 1..4](f(i))",
        "block(local(a := 1, b), b := a + 1, b^2)", "mmaReplaceAll(diff[x, x](sin(x)^2), mmaRule(x, pi / 4))",
        "diff[t, t](y(t)) + y(t) = 0", "c(n, x) := n * x^2",
        "plot(sin(x), {x, 0, 1})", "5/4 * x - 2 * y"]


def test_converted_program_runs():
    ws = convert_text("""fib[0] = 0; fib[1] = 1;
fib[n_] := fib[n] = fib[n - 1] + fib[n - 2]
s = 0; Do[s += k^2, {k, 1, 10}]
sq = Map[#^2 &, Range[4]]
sol = Solve[x^2 - 5 x + 6 == 0, x]
vals = x /. sol
r = (a + b) /. a + c_ :> c""")
    out = io.StringIO()
    it = run_text(ws + "check(fib(15) = 610)\ncheck(s = 385)\ncheck(sq = list(1, 4, 9, 16))\n"
                       "check(sort(vals) = list(2, 3))\ncheck(r = b)\n", out=out)
    assert it.failed == [] and it.passed == 5, out.getvalue()


def test_pattern_rules_and_library():
    it, _ = None, None
    out = io.StringIO()
    it = run_text("""
check(g(1, 2, 3) /. g(?a, ?b...) -> h(b, a) = h(2, 3, 1))
check(x + y + z /. x + ?r -> r = y + z)
check(sin(u) + sin(v) /. sin(?w) -> cos(w) = cos(u) + cos(v))
check(f(2) + f(t) /. cond(f(?k), headQ(k, "Integer")) -> k^2 = 4 + f(t))
check(x + 1 /. list(list(x -> 1), list(x -> 2)) = list(2, 3))
check(join(list(1), list(2, 3)) = list(1, 2, 3))
check(select(range(10), n |-> evenQ(n)) = list(2, 4, 6, 8, 10))
check(total(range(4)) = 10)
check(part(list(1, 2, 3, 4), Span(2, 3)) = list(2, 3))
check(length(subsets(list(a, b, c))) = 8)
check(fold((p, q) |-> p q, 1, range(5)) = 120)
check(sum[r : 1 .. 7/2](r) = 6)
check(dot(matrix(list(1, 2), list(3, 4)), list(1, 1)) = list(3, 7))
""", out=out)
    assert it.failed == [] and it.passed == 13, out.getvalue()


def test_clauses_guards_sums_and_function_values():
    ws = convert_text("""mmS[{r_, s_}, {rr_, ss_}] := r rr + s ss
P[_, _][_] := 0
P[1, 0][x_] := x^2
f[x_] /; x > 0 := Sqrt[x]
f[x_] := 0
S1 = Sum[i^2, {i, 1, p}]
T = Table[k, {k, 1, 9, 2}]
a[n_] := Subscript[c, n] + 1
Subscript[c, 1] = 10;
degs = Map[Total, {{1, 2}, {3, 4}}]
pr = Product[k, {k, 1, 5}]
grad = D[x^2 y, {{x, y}}]""")
    out = io.StringIO()
    it = run_text(ws + """check(mmS(list(1, 2), list(3, 4)) = 11)
check(P(0, 0, y) = 0)
check(P(1, 0, y) = y^2)
check(f(4) = 2)
check(f(-3) = 0)
check(S1 = p (p + 1) (2 p + 1)/6)
check(T = list(1, 3, 5, 7, 9))
check(a(1) = 11)
check(degs = list(3, 7))
check(pr = 120)
check(grad = list(2 x y, x^2))
check(cases(list(1, a, 2), cond(?n, headQ(n, "Integer"))) = list(1, 2))
""", out=out)
    assert it.failed == [] and it.passed == 12, out.getvalue()


def test_notebook_files_are_read_without_mathematica(tmp_path):
    import pathlib
    from wolfsymb.convert import convert_notebook
    from wolfsymb.notebook import notebook_cells
    nb = str(pathlib.Path(__file__).parents[1] / "data" / "sample.nb")
    cells = notebook_cells(nb)
    assert [k for k, _ in cells] == ["Title", "Text", "code", "code"]
    assert cells[2][1] == "f[x_]:=(x)^(2)+3 x;\nt=Table[f[i],{i,1,3}]"
    ws = convert_notebook(nb)
    assert '"== Sample derivation"' in ws and "t := table[i : 1..3](f(i))" in ws and "r := mmaReplaceAll(a + b, {mmaRule(a, 1 / 2)})" in ws
    out = io.StringIO()
    it = run_text(ws + "check(t = list(4, 10, 18))\ncheck(r = b + 1/2)\n", out=out)
    assert it.failed == [] and it.passed == 2, out.getvalue()


def test_pattern_definitions_and_named_functions_as_values():
    ws = convert_text("""Bar[u_ + v_ I] := u - v I
f[x_] := x^2
g = 2 f + 1
m = Map[f, {1, 2, 3}]
""")
    out = io.StringIO()
    it = run_text(ws + """check(Bar(a + b I) = a - b I)
check(Bar(3 + 4 I) = Bar(3 + 4 I))
check(m = list(1, 4, 9))
check(g = 2 f + 1)
check(f(3) = 9)
""", out=out)
    assert it.failed == [] and it.passed == 5, out.getvalue()


def test_parameter_tests_become_guards_and_apply_splices():
    ws = convert_text("""k[x_?(# > 1 &)] := 1
p[x_?EvenQ] := x/2
HoldPattern[h[x_]] := x + 1
s = Plus @@ {a, b, c}
t = Times @@ {a, b, 2}
mx = Max @@ {1, 5, 2}
""")
    assert "cond(k(x), apply(s1 |-> s1 > 1, x)) := 1" in ws
    out = io.StringIO()
    it = run_text(ws + """check(k(2) = 1)
check(k(0) = k(0))
check(p(4) = 2)
check(h(1) = 2)
check(s = a + b + c)
check(t = 2 a b)
check(mx = 5)
""", out=out)
    assert it.failed == [] and it.passed == 7, out.getvalue()


def test_clear_and_notebook_boxes():
    from wolfsymb.notebook import _decode
    assert _decode(r'''RowBox[{SuperscriptBox["Ax", "\[Prime]\[Prime]", MultilineFunction->None], "[", "r", "]"}]''') == "Ax''[r]"
    assert _decode(r'''SuperscriptBox["f", TagBox[RowBox[{"(", RowBox[{"1", ",", "0"}], ")"}], Derivative]]''') \
        == "Derivative[1,0][f]"
    assert _decode(r'''SubscriptBox["sol", RowBox[{"\[LeftDoubleBracket]", "1", "\[RightDoubleBracket]"}]]''') \
        == "(sol)[[1]]"
    assert _decode(r'''RowBox[{"m\.b2", "=", "3"}]''') == "m\u00b2=3"
    ws = convert_text("x = 3; y = x^2\nClear[x]\nz = D[x^3, x]\nm\u00b2 = 4\n")
    assert "clear(x)" in ws and "m2 := 4" in ws
    out = io.StringIO()
    it = run_text(ws + "check(y = 9)\ncheck(z = 3 x^2)\n", out=out)
    assert it.failed == [] and it.passed == 2, out.getvalue()


def test_part_assignment():
    ws = convert_text("""m = {{1, 2}, {3, 4}}; m[[1, 2]] = x; v = {1, 2, 3}; v[[All]] = 0;
f[n_] := Module[{t = Table[0, {n}]}, Do[t[[k]] = k^2, {k, n}]; t]
w = f[3]
""")
    assert "setPart(m, 1, 2, x)" in ws
    out = io.StringIO()
    it = run_text(ws + "check(m = list(list(1, x), list(3, 4)))\ncheck(v = list(0, 0, 0))\ncheck(w = list(1, 4, 9))\n",
                  out=out)
    assert it.failed == [] and it.passed == 3 and "»" not in out.getvalue(), out.getvalue()


def test_listable_assuming_previous_result_and_appends():
    ws = convert_text("""b = Together[{1/x + 1/y, 1/x - 1}]
c = Map[f, a1 + a2]
e = Integrate[r, {r, eps, 1}]
x1 = 7
y1 = % + 1
l = {}; AppendTo[l, 1]; AppendTo[l, 2]; PrependTo[l, 0]
R[l1_][f0_][f1_] := l1 f0 f1
z = R[a][b][c]
o = Table[1, 3]
""")
    out = io.StringIO()
    it = run_text(ws + """check(b = list((x + y)/(x y), (1 - x)/x))
check(c = f(a1) + f(a2))
check(e = 1/2 - eps^2/2)
check(y1 = 8)
check(l = list(0, 1, 2))
check(z = a b c)
check(o = list(1, 1, 1))
""", out=out)
    assert it.failed == [] and it.passed == 7, out.getvalue()


def test_head_replacement_by_a_function():
    ws = convert_text("eq = Ax''[r] + 2 Ax'[r] + Ax[r]\nv = eq /. Ax -> (Exp[-#] &)\nw = eq /. Ax -> Function[r, r^3]\n")
    out = io.StringIO()
    it = run_text(ws + "check(v = 0)\ncheck(w = 6 r + 6 r^2 + r^3)\n", out=out)
    assert it.failed == [] and it.passed == 2, out.getvalue()


def test_more_list_matrix_and_string_functions():
    ws = convert_text("""a = DeleteCases[{1, x, 2, y}, _Integer]
b = Delete[{a1, a2, a3}, 2]
c = PadRight[{1, 2}, 4]
d = MapAt[f, {1, 2, 3}, 2]
e = MapThread[g, {{1, 2}, {3, 4}}]
s = Plus @@@ {{u, v}, {w, 1}}
m = MatrixExp[{{0, t}, {0, 0}}]
bm = ArrayFlatten[{{{{1}}, {{2}}}, {{{3}}, {{4}}}}]
pt = ParallelTable[i^2, {i, 3}]
st = StringRiffle[{"a", "b"}, ", "]
""")
    out = io.StringIO()
    it = run_text(ws + """check(a = list(x, y))
check(b = list(a1, a3))
check(c = list(1, 2, 0, 0))
check(d = list(1, f(2), 3))
check(e = list(g(1, 3), g(2, 4)))
check(s = list(u + v, w + 1))
check(m = list(list(1, t), list(0, 1)))
check(bm = list(list(1, 2), list(3, 4)))
check(pt = list(1, 4, 9))
""", out=out)
    assert it.failed == [] and it.passed == 9, out.getvalue()
    assert it.env["st"] == "a, b"


def test_re_im_stay_unevaluated_unless_decided():
    ws = convert_text("""a = ComplexExpand[Im[x + 2 I y]]
b = Im[Gamma[1/3 + I b0]]
c = b /. b0 -> 1
d = ComplexExpand[Re[Exp[I t]]]
l = PolyLog[2, 1/2] + Cot[x] + ArcSinh[y]
""")
    assert "polyLog(2, 1 / 2)" in ws and "cot(x)" in ws        # Cot is a head of its own (gap 6)
    out = io.StringIO()
    it = run_text(ws + """check(a = 2 y)
check(d = cos(t))
show(b)
show(N(c, 10))
""", out=out)
    assert it.failed == [] and it.passed == 2, out.getvalue()
    assert "im(" in out.getvalue() and "-0.49486889" in out.getvalue(), out.getvalue()


def test_supported_assumptions_used_and_other_options_rejected():
    ws = convert_text("""a = Simplify[Sqrt[r^2] + Sqrt[s^2], r > 0]
b = Simplify[Sqrt[x^2], Assumptions -> x > 0]
c = Integrate[x, {x, 0, 1}]
""")
    out = io.StringIO()
    it = run_text(ws + "check(a = r + sqrt(s^2))\ncheck(b = x)\ncheck(c = 1/2)\n", out=out)
    assert it.failed == [] and it.passed == 3, out.getvalue()
    from wolfsymb.convert import convert_report
    report = convert_report('Integrate[x,{x,0,1},Assumptions->q>0,GenerateConditions->False]')
    assert not report['executable'] and report['diagnostics'][0]['kind'] == 'option'


def test_cells_with_blank_lines_continuations_and_packages(tmp_path):
    from wolfsymb.convert import _convert_cells
    from wolfsymb.convert import convert_report
    report = convert_report('<<xAct`xTensor`')
    assert not report['executable'] and report['diagnostics'][0]['kind'] == 'dependency'
    ws = _convert_cells(["MIs={(* level 3 *)\n\nG[1],\n\nG[2]}", "x = 0.25\\\n0 + 1"])
    assert "MIs := {G(1), G(2)}" in ws
    out = io.StringIO()
    it = run_text(ws + "check(x = 5/4)\n", out=out)
    assert it.failed == [] and it.passed == 1, out.getvalue()


def test_arity_overloads_and_sequence_parameters():
    ws = convert_text("""F[x_] := x^2
F[x_, y_] := x y
F[0] = 7
g[x__] := Plus[x]
h[a_, rest___] := {a, Length[{rest}]}
k[x__] := f[x] + 1
""")
    out = io.StringIO()
    it = run_text(ws + """check(F(3) = 9)
check(F(2, 5) = 10)
check(F(0) = 7)
check(g(1, 2, 3) = 6)
check(h(1) = list(1, 0))
check(h(1, 2, 3) = list(1, 2))
check(F(1, 2, 3) = F(1, 2, 3))
check(k(a, b) = f(a, b) + 1)
""", out=out)
    assert it.failed == [] and it.passed == 8, out.getvalue()


def test_literal_symbol_parameters_rhs_conditions_and_list_definitions():
    ws = convert_text("""A[i_, i_, pmax, x_] := a[i, i]
A[i_, j_, pmax, x_] := 0 /; i != j
A[i_, i_, pmax - 1, x_] := 0
{{B[1, x_], B[2, x_]}} = {{xi[x], et[x]}}
{u1, u2} = {3, 4}
""")
    assert "A(?i, ?i, pmax, ?x) := a(i, i)" in ws and "cond(A(?i, ?j, pmax, ?x), i != j) := 0" in ws
    out = io.StringIO()
    it = run_text(ws + """check(A(2, 2, pmax, y) = a(2, 2))
check(A(1, 2, pmax, y) = 0)
check(A(1, 1, pmax - 1, y) = 0)
check(A(1, 1, q, y) = A(1, 1, q, y))
check(B(2, t) = et(t))
check(u2 = 4)
""", out=out)
    assert it.failed == [] and it.passed == 6, out.getvalue()


def test_numerical_values_in_further_computation():
    out = io.StringIO()
    it = run_text("cc := N(1/3 + 1/7, 10)\nQ := 2 * cc - 1\ncheck(Q = 2 * 10/21 - 1 + (2 * cc - 2 * 10/21))\nshow(N(Q))\n", out=out)
    assert it.failed == [] and "-0.0476190476" in out.getvalue(), out.getvalue()


def test_reap_sow_partitions_flatten_levels_and_reserved_names():
    ws = convert_text("""p = IntegerPartitions[5, 2]
q = IntegerPartitions[4, {2}]
r = Reap[Do[Sow[i^2], {i, 3}]]
DistributeIntoNodes[n_, k_] := Flatten[DeleteCases[Flatten[Reap[Do[Sow[Permutations[PadRight[IntegerPartitions[n, k][[i]], k]]], {i, 1, Length[IntegerPartitions[n, k]]}]], 2], Null], 1]
d = DistributeIntoNodes[2, 2]
f1 = Flatten[{{1, {2}}, {3}}, 1]
eta[x_] := x^2
sum = 0; Do[sum += k, {k, 3}]
""")
    assert "etaX(x) := x^2" in ws and "sumX := 0" in ws
    out = io.StringIO()
    it = run_text(ws + """check(p = list(list(5), list(4, 1), list(3, 2)))
check(q = list(list(3, 1), list(2, 2)))
check(r = list(Null, list(list(1, 4, 9))))
check(d = list(list(2, 0), list(0, 2), list(1, 1)))
check(f1 = list(1, list(2), 3))
check(etaX(3) = 9)
check(sumX = 6)
""", out=out)
    assert it.failed == [] and it.passed == 7, out.getvalue()


def test_unicode_names_and_brace_lists():
    out = io.StringIO()
    it = run_text("""α := 2
f(θ) := θ^2 + 1
Γnew := {1, 2, α}
A := 2πr
g := x ↦ x^2
check(α^2 = 4)
check(f(3) = 10)
check(Γnew = list(1, 2, 2))
check(length({}) = 0)
check(A = 2 pi r)
check(g(3) = 9)
check(exp(1) = ℯ)
check(diff[φ](sin(φ)) = cos(φ))
show(Γnew)
""", out=out)
    assert it.failed == [] and it.passed == 8, out.getvalue()
    assert "{1, 2, 2}" in out.getvalue()
    ws = convert_text("ω = 2; f[θ_] := Sin[θ] ω\nv = {α, β}")
    assert "f(θ) := sin(θ) * ω" in ws and "v := {α, β}" in ws


def test_parallel_heads_become_parallel_forms():
    ws = convert_text("""p2 = ParallelTable[i j, {i, 2}, {j, 0, 4, 2}]
ps = ParallelSum[k^2, {k, 1, 10}]
pm = ParallelMap[#^2 &, {1, 2, 3}]
""")
    assert "parallelTable[i : 1..2](table[j" in ws          # only the outermost iterator is split
    assert "parallelSum[k" in ws and "parallelMap(" in ws
    out = io.StringIO()
    it = run_text(ws + """check(p2 = list(list(0, 2, 4), list(0, 4, 8)))
check(ps = 385)
check(pm = list(1, 4, 9))
""", out=out)
    assert it.failed == [] and it.passed == 3, out.getvalue()


def test_product_log_maps_to_the_kernel_function():
    ws = convert_text("v = D[ProductLog[x], x]\n")
    assert "productLog(x)" in ws
    it = run_text(ws + "check(v = productLog(x) / (x * (1 + productLog(x))))\n", out=io.StringIO())
    assert it.failed == [] and it.passed == 1
