"""Mathematica constructs needed by the A3 bootstrap notebook (wolfsymb/mmacompat.py, bindings/modular.cpp):
evaluated through the Mathematica bridge session, the path of WolfSymb[...] in the Mathematica package."""

import pytest

from wolfsymb import _core, api
from wolfsymb.mathematica_bridge import Session


@pytest.fixture(scope="module")
def session():
    return Session()


def ev(session, text):
    r = session.eval(text)
    assert r["ok"], (text, r.get("error"))
    return r["output"]


def same(session, text, expected):
    """text and the Mathematica value expected agree (compared inside WolfSymb)."""
    out = ev(session, text)
    if out == expected:
        return
    check = ev(session, f"Simplify[({out}) - ({expected})]")
    assert check == "0", (text, out, expected)


CASES = [
    # P1: linear algebra modulo a prime
    ("MatrixRank[{{1, 2}, {2, 4}}, Modulus -> 7]", "1"),
    ("NullSpace[{{1, 2}, {2, 4}}, Modulus -> 7]", "{{5, 1}}"),
    ("NullSpace[{{1, 2, 3}}, Modulus -> 7]", "{{4, 0, 1}, {5, 1, 0}}"),
    ("RowReduce[{{1, 2}, {3, 4}}, Modulus -> 7]", "{{1, 0}, {0, 1}}"),
    ("LinearSolve[{{1, 2}, {3, 4}}, {1, 1}, Modulus -> 7]", "{6, 1}"),
    ("MatrixRank[{{1/2, 1}, {1, 2}}, Modulus -> 7]", "1"),
    ("MatrixRank[SparseArray[{{1, 1} -> 1, {2, 2} -> 2, {3, 1} -> 1/3}, {3, 3}], Modulus -> 5]", "2"),
    ("PowerMod[3, -1, 7]", "5"),
    ("ArrayRules[SparseArray[{{1, 2} -> 3}, {2, 2}]]", "{{1, 2} -> 3, {_, _} -> 0}"),
    ("ArrayRules[{{0, 2}, {3, 0}}]", "{{1, 2} -> 2, {2, 1} -> 3, {_, _} -> 0}"),
    # P1: series, Bernoulli, polynomials
    ("SeriesCoefficient[Series[Exp[x eh]/(1 - eh), {eh, 0, 3}], 2]", "1 + x + x^2/2"),
    ("Normal[(1 + eh + O[eh]^3)^2]", "1 + 2*eh + eh^2"),
    ("Normal[Exp[x + O[x]^4]]", "1 + x + x^2/2 + x^3/6"),
    ("Normal[Log[1 + x + O[x]^3]]", "x - x^2/2"),
    ("Table[SeriesCoefficient[Series[1/(1 - x), {x, 0, 3}], n], {n, 0, 3}]", "{1, 1, 1, 1}"),
    ("SeriesCoefficient[x + O[x]^3, 5]", "Indeterminate"),
    ("Normal[Series[1/(1 - e), {e, 0, 3}] e^-2 e^2]", "1 + e + e^2 + e^3"),
    ("ser = Series[Exp[x]/x^2, {x, 0, 1}]; {Head[ser] =!= SeriesData, ser[[4]], ser[[5]], ser[[3]]}",
     "{False, -2, 2, {1, 1, 1/2, 1/6}}"),
    ("BernoulliB[3, a]", "a/2 - (3*a^2)/2 + a^3"),
    ("BernoulliB[4]", "-1/30"),
    ("BernoulliB[1]", "-1/2"),
    ("CoefficientRules[Expand[(x + y)^2], {x, y}]", "{{2, 0} -> 1, {1, 1} -> 2, {0, 2} -> 1}"),
    ("CoefficientRules[x^2 y + 3 x z + 5 + y^3, {x, y, z}]",
     "{{2, 1, 0} -> 1, {1, 0, 1} -> 3, {0, 3, 0} -> 1, {0, 0, 0} -> 5}"),
    ("Exponent[x^-2 + x + x^3, x, List]", "{-2, 1, 3}"),
    ("InterpolatingPolynomial[{{1, 1}, {2, 4}, {3, 9}}, p]", "p^2"),
    # P1: associations
    ("Association[{a -> 1}][a]", "1"),
    ("Lookup[<|a -> 1|>, b, 0]", "0"),
    ("AssociationThread[{a, b}, {1, 2}]", "<|a -> 1, b -> 2|>"),
    ("KeyValueMap[f, <|a -> 1|>]", "{f[a, 1]}"),
    ("KeyExistsQ[<|a -> 1|>, a]", "True"),
    ("KeySelect[<|a -> 1, b -> 2|>, # === a &]", "<|a -> 1|>"),
    ("as = <|{1, 0} -> 3, b -> 4|>; {as[{1, 0}], as[c], Lookup[as, Key[{1, 0}], 0], Lookup[as, {b, z}, 0]}",
     '{3, Missing["KeyAbsent", c], 3, {4, 0}}'),
    ("Module[{as = <||>}, Do[If[k > 1, as[k] = k^2], {k, 3}]; {as, Length[as], Normal[2 as], Values[as], Keys[as]}]",
     "{<|2 -> 4, 3 -> 9|>, 2, {2 -> 8, 3 -> 18}, {4, 9}, {2, 3}}"),
    ("f /@ <|a -> 1, b -> 2|>", "<|a -> f[1], b -> f[2]|>"),
    ("tab = Association[CoefficientRules[Expand[3 F0 T2 + F2], {F0, F2, T2}]]; Lookup[tab, Key[{1, 0, 1}], 0]", "3"),
    # P2: tensors and lists
    ("Outer[Times, {1, 2}, {3, 4}]", "{{3, 4}, {6, 8}}"),
    ("Outer[Times, {{1, 2}}, {3, 4}]", "{{{3, 4}, {6, 8}}}"),
    ("Dimensions[Transpose[ConstantArray[0, {2, 3, 4}], {2, 3, 1}]]", "{4, 2, 3}"),
    ("Transpose[Array[a, {2, 3, 4}], {2, 3, 1}][[4, 1, 2]]", "a[1, 2, 4]"),
    ("Reverse[{{1, 2}, {3, 4}}, {1, 2}]", "{{4, 3}, {2, 1}}"),
    ("Array[g[##] &, {2}]", "{g[1], g[2]}"),
    ("h[v_List] := Total[v]; Array[h[{##}] &, {2, 2}]", "{{2, 3}, {3, 4}}"),
    ("ReplacePart[{0, 0, 0}, 2 -> 1]", "{0, 1, 0}"),
    ("ReplacePart[{{0, 0}, {0, 0}}, {{1, 1}, {2, 2}} -> 1]", "{{1, 0}, {0, 1}}"),
    ("UnitVector[3, 2]", "{0, 1, 0}"),
    ("DeleteDuplicatesBy[{1, 2, 3, 4}, Mod[#, 2] &]", "{1, 2}"),
    ("Cases[{f[1], g[2], f[3]}, f[_]]", "{f[1], f[3]}"),
    ("Extract[{{a, b}, {c, d}}, {{1, 2}, {2, 1}}]", "{b, c}"),
    ("{RotateLeft[{1, 2, 3}], LengthWhile[{0, 0, 1, 0}, # == 0 &], ArrayDepth[ConstantArray[0, {2, 2, 2}]]}",
     "{{2, 3, 1}, 2, 3}"),
    ("A = Array[a, {2, 2, 2}]; A[[Sequence @@ {1, 2, 1}]]", "a[1, 2, 1]"),
    ("l = {1, 2, 3, 4}; {l[[2 ;; 3]], l[[;; -2]]}", "{{2, 3}, {1, 2, 3}}"),
    ("MapAt[Together, {{1} -> 1/x + 1/y}, {All, 2}]", "{{1} -> (x + y)/(x*y)}"),
    ("ToString[x^2, InputForm]", '"x^2"'),
    # P3
    ("Rationalize[0.3333333333, 10^-8]", "1/3"),
    ("FindIntegerNullVector[{N[Pi, 30], N[2 Pi, 30]}]", "{-2, 1}"),
    ("LatticeReduce[{{1, 0, 3}, {0, 1, 5}}]", "{{-2, 1, -1}, {-1, 1, 2}}"),
    ("LatticeReduce[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]", "{{0, 0, 1}, {-1, 1, 0}, {2, 1, 0}}"),
    ("Array[f[{##}] &, {2, 2}]", "{{f[{1, 1}], f[{1, 2}]}, {f[{2, 1}], f[{2, 2}]}}"),
    ("Map[f, {{1, 2}}]", "{f[{1, 2}]}"),
    ("FindIntegerNullVector[{N[Zeta[9]/3 + 2 Zeta[3]^3, 60], N[Zeta[9], 60], N[Zeta[3]^3, 60]}]", "{-3, 1, 6}"),
    # evaluation semantics the notebook relies on
    ("TrueQ[1 == 1] && !TrueQ[x == y]", "True"),
    ("qr[l_] := {{1} -> a, {2} -> b}; Sum[rule[[2]], {rule, qr[0]}]", "a + b"),
    ("opt[a_, b_ : 5] := a + b; {opt[1], opt[1, 2]}", "{6, 3}"),
    ("mr[l_] := <|1 -> l, 2 -> l^2|>; mr[3][2]", "9"),
    ("If[True, ga = 1; gb = 2]; {ga, gb}", "{1, 2}"),
    ("Module[{q = 1}, q = 3; q]; q", "q"),
    ("cc[{}] = 7; cc[{}]", "7"),
    ("Last[AbsoluteTiming[2 + 2]]", "4"),
    ("Simplify /@ {a -> (x^2 - 1)/(x - 1)}", "{a -> x + 1}"),
]


@pytest.mark.parametrize("text,expected", CASES)
def test_bridge_construct(session, text, expected):
    same(session, text, expected)


def test_modular_kernel_direct():
    n = api.number
    assert _core.mod_matrix("rank", [[-1, 2 ** 70], [2, 3]], 2, 2, "7") == 1      # 2^70 = 2 mod 7
    assert _core.mod_matrix("rank", ([0, 1], [1, 0], [n(1) / 3, 5]), 2, 2, "7") == 2
    assert _core.mod_matrix("solve", [[1, 2], [2, 4]], 2, 2, "7", [1, 3]) is None   # inconsistent
    with pytest.raises(Exception, match="prime"):
        _core.mod_matrix("rank", [[1]], 1, 1, "6")
    with pytest.raises(Exception, match="divisible"):
        _core.mod_matrix("rank", [[n(1) / 7]], 1, 1, "7")


def test_modular_rank_agrees_with_exact_rank():
    import random
    rnd = random.Random(5)
    m = [[rnd.randint(-50, 50) if rnd.random() < 0.4 else 0 for _ in range(9)] for _ in range(7)]
    m.append([a + b for a, b in zip(m[0], m[1])])
    exact = api.matrix_rank([[n for n in r] for r in m]) if hasattr(api, "matrix_rank") else None
    p = "32452843"
    rank = _core.mod_matrix("rank", m, 8, 9, p)
    null = _core.mod_matrix("null", m, 8, 9, p)
    assert len(null) == 9 - rank
    for v in null:
        for r in m:
            assert sum(a * b for a, b in zip(r, v)) % int(p) == 0
    if exact is not None:
        assert int(str(exact)) == rank


def test_bernoulli_polynomial_identity():
    x = api.symbol("x")
    for n in range(1, 8):
        # B_n(x + 1) - B_n(x) = n x^(n - 1)
        d = api.expand(_core.bernoulli_b(n, x + 1) - _core.bernoulli_b(n, x))
        assert d == api.expand(n * x ** (n - 1))


def test_series_product_keeps_relative_precision():
    e = api.symbol("e")
    s = api.series(1 / (1 - e), e, 0, 3)
    assert ((s * e ** -2) * e ** 2).remainder_exponent == 4
    assert (s * e ** 10).remainder_exponent == 14
    assert (s / e ** 3).remainder_exponent == 1


def test_parser_association_literal():
    from wolfsymb.mathematica import parse_program
    tree = parse_program("<|a -> 1, b -> <||>|>")
    assert "Association" in str(tree)
