"""FacetIR projections, the Mathematica bridge, serialisation and summaries."""

import json

import wolfsymb as ws

import pytest

from wolfsymb import (
    EulerGamma,
    I,
    _core,
    describe,
    deserialize,
    diff,
    evaluate,
    exp,
    expand,
    from_mathematica,
    function,
    latex,
    parse,
    pi,
    rational,
    serialize,
    sin,
    sqrt,
    symbols,
    terms,
    to_mathematica,
    to_text,
    zeta,
)
from wolfsymb.errors import (
    DeserializationError,
    ExactnessError,
    UnsupportedDomainError,
    UnsupportedInterchangeError,
)

x, y, z = symbols("x y z")
g = function("g", 2)

PROJECTIONS = ["surface", "strict", "core", "object"]


@pytest.mark.parametrize("projection", PROJECTIONS)
def test_round_trip(projection):
    e = rational(1, 2) + sin(pi * x) ** 2 - 3 * I * y / z + diff(g(x, y), x) + EulerGamma + sqrt(x * y)
    assert parse(to_text(e, projection), projection) == e


def test_canonical_core_and_object():
    assert to_text(x + 1, "core") == "(+ x 1)"
    assert to_text(x**2 - y / 2, "core") == "(+ (^ x 2) (* -1/2 y))"
    assert to_text(rational(3, 4), "strict") == "rat(3, 4)"
    obj = json.loads(to_text(x**2, "object"))
    assert obj == {"head": "^", "args": [{"atom": "sym", "value": "x"}, {"atom": "int", "value": "2"}]}


def test_surface_printing():
    assert to_text(expand((x + y) ** 3)) == "x^3 + 3 * x^2 * y + 3 * x * y^2 + y^3"
    assert to_text(1 - x) == "1 - x"
    assert to_text(-(x + y)) == "-(x + y)"
    assert to_text(x / (2 * y)) == "x / (2 * y)"
    assert to_text(1 / sqrt(x)) == "1 / sqrt(x)"
    assert to_text(rational(1, 2) - 3 * I) == "1/2 - 3 * I"


def test_facet_syntax_features():
    assert parse("x # comment\n + 1") == x + 1
    assert parse("x #| block #| nested |# |# + 1") == x + 1
    assert parse("g{x, y}") == g(x, y)
    assert parse("diff[x, x](sin(x))") == -sin(x)
    assert parse("x -1") == x - 1
    assert parse("-x^2") == -x**2  # FacetIR §5.2 (2026-10-24): prefix minus binds below ^
    assert parse("2 x^2 - 3x") == 2 * x**2 - 3 * x  # juxtaposition (§5.5)
    assert parse("x^2 /. x -> 3") == 9
    with pytest.raises(UnsupportedInterchangeError):
        parse("int[x : 0..1](x)")
    with pytest.raises(UnsupportedInterchangeError):
        parse("simplify(x) @ assume(x >= 0)")
    with pytest.raises(UnsupportedInterchangeError):
        parse("a_k")
    with pytest.raises(ExactnessError):
        parse("3.14")


# Tree-level conformance with the examples in FacetIR docs/examples.md.
FACET_EXAMPLES = [
    ("x + 1", "(+ x 1)", "+(x, 1)"),
    ("x * 2 + 1", "(+ (* x 2) 1)", "+(*(x, 2), 1)"),
    ("x ^ 2", "(^ x 2)", "^(x, 2)"),
    ("-x + -1", "(+ (neg x) -1)", "+(neg(x), -1)"),
    ("a / b", "(/ a b)", "/(a, b)"),
    ("sin(x)", "(sin x)", "sin(x)"),
    ("cos(pi * x)", "(cos (* pi x))", "cos(*(pi, x))"),
    ("sqrt(x ^ 2)", "(sqrt (^ x 2))", "sqrt(^(x, 2))"),
    ("f(a, b)", "(f a b)", "f(a, b)"),
    ("f{a, b}", "(f a b)", "f(a, b)"),
    ("x |-> x ^ 2", "(lam (binder x _) (^ x 2))", "lam(binder(x, _), ^(x, 2))"),
    ("int[x : 0..1](sin(pi * x))", "(int (binder x (range 0 1)) (sin (* pi x)))",
     "int(binder(x, range(0, 1)), sin(*(pi, x)))"),
    ("lim[x -> 0](sin(x) / x)", "(lim (binder x (approach 0)) (/ (sin x) x))",
     "lim(binder(x, approach(0)), /(sin(x), x))"),
    ("diff[x](sin(x))", "(diff (sin x) x)", "diff(sin(x), x)"),
    ("diff[x, y](f(x, y))", "(diff (f x y) x y)", "diff(f(x, y), x, y)"),
    ("a_k", "(idx a (down k))", "idx(a, down(k))"),
    ("v[i]", "(at v i)", "at(v, i)"),
    ("?a", "(meta a :kind one)", "meta(a, kind=one)"),
    ("simplify(sqrt(x ^ 2)) @ assume(x >= 0)", "(simplify (sqrt (^ x 2)) :assume (>= x 0))",
     "simplify(sqrt(^(x, 2)), assume=>=(x, 0))"),
    ("simplify(sqrt(x ^ 2)) @ assume(x >= 0) @ via(sympy)",
     "(simplify (sqrt (^ x 2)) :assume (>= x 0) :via sympy)",
     "simplify(sqrt(^(x, 2)), assume=>=(x, 0), via=sympy)"),
    ("f |> g", "(|> f g)", "|>(f, g)"),
]


@pytest.mark.parametrize("surface,core,strict", FACET_EXAMPLES)
def test_facet_conformance(surface, core, strict):
    assert _core.facet_convert(surface, "surface", "core") == core
    assert _core.facet_convert(surface, "surface", "strict") == strict
    assert _core.facet_convert(core, "core", "strict") == strict
    assert _core.facet_convert(strict, "strict", "core") == core
    obj = _core.facet_convert(core, "core", "object")
    assert _core.facet_convert(obj, "object", "core") == core
    # Surface printing re-reads to the same tree.
    assert _core.facet_convert(_core.facet_convert(core, "core", "surface"), "surface", "core") == core


def test_facet_object_example():
    obj = _core.facet_convert("simplify(sqrt(x^2)) @ assume(x >= 0)", "surface", "object")
    assert json.loads(obj) == {
        "head": "simplify",
        "args": [{"head": "sqrt", "args": [{"head": "^", "args": [
            {"atom": "sym", "value": "x"}, {"atom": "int", "value": "2"}]}]}],
        "attrs": {"assume": {"head": ">=", "args": [
            {"atom": "sym", "value": "x"}, {"atom": "int", "value": "0"}]}},
    }


def test_latex():
    assert latex(sqrt(x) / (1 + y**2)) == r"\frac{\sqrt{x}}{y^{2} + 1}"
    assert latex(pi * I) == r"\mathrm{i} \pi"
    assert latex(exp(x)) == r"e^{x}"


def test_mathematica_bridge():
    e = rational(1, 2) + x**2 * sin(pi * y) / sqrt(z) - 3 * I + exp(x) + zeta(3)
    assert from_mathematica(to_mathematica(e)) == e
    assert from_mathematica(to_mathematica(e, full_form=True)) == e
    assert from_mathematica("2 x Sin[x]^2 + E^x - Rational[1, 3] + Complex[0, 2]") == \
        2 * x * sin(x) ** 2 + exp(x) - rational(1, 3) + 2 * I
    assert to_mathematica(diff(g(x, y), x, 2)) == "Derivative[2, 0][g][x, y]"
    with pytest.raises(ExactnessError):
        from_mathematica("x + 1.5")


def test_serialization():
    e = (x + 1) ** 2 * sin(x + 1) + rational(123456789012345678901234567890, 7) - I * y
    data = serialize(e)
    assert isinstance(data, bytes)
    assert deserialize(data) == e
    assert serialize(deserialize(data)) == data
    with pytest.raises(DeserializationError):
        deserialize(data[:-2])
    with pytest.raises(DeserializationError):
        deserialize(b"\x00" * 10)
    with pytest.raises(DeserializationError):
        deserialize(data, max_bytes=4)


def test_evaluate():
    assert evaluate((x + 1) ** 2, {x: 2}) == 9
    v = evaluate(exp(pi * I / 3), backend="arb", digits=25)
    assert v.real.startswith("0.5000000000")
    assert abs(complex(v) - complex(0.5, 0.8660254037844386)) < 1e-15
    assert float(evaluate(zeta(2) * 6 / pi**2, backend="arb", digits=30)) == pytest.approx(1.0, abs=1e-28)
    with pytest.raises(UnsupportedDomainError):
        evaluate(x, backend="arb")


def test_describe_and_terms():
    e = expand((1 + x + y) ** 10)
    d = describe(e)
    assert d["terms"] == 66 and d["free_symbols"] == ["x", "y"]
    assert len(terms(e, 0, 5)) == 5
    assert len(terms(e, 60, 50)) == 6


def test_mathematica_syntax_option():
    f = function("f", 1)
    e = x**2 * sin(pi * y) + f(x)
    assert ws.get_syntax() == "facet"
    with ws.syntax("mathematica"):
        assert repr(e) == "x^2*Sin[Pi*y] + f[x]"
        assert parse("x^2 Sin[Pi y] + f[x]") == e  # default dialect follows the syntax
    assert repr(e) == "x^2 * sin(pi * y) + f(x)"
    assert to_text(e, "mathematica") == "x^2*Sin[Pi*y] + f[x]"
    assert to_text(rational(1, 2) * x, "fullform") == "Times[Rational[1, 2], x]"
    assert parse(to_text(e, "fullform"), "fullform") == e
    with pytest.raises(ValueError):
        ws.set_syntax("tex")


def test_mathematica_reader_extensions():
    f = function("f", 1)
    alpha, Gamma = ws.symbols("alpha Gamma")
    assert from_mathematica("f'[x] + f''[x]") == diff(f(x), x) + diff(f(x), x, 2)
    assert from_mathematica("D[Sin[x]^2, x]") == diff(sin(x) ** 2, x)
    assert from_mathematica("D[x^5 y^2, {x, 3}, y]") == diff(diff(x**5 * y**2, x, 3), y)
    assert from_mathematica("\\[Alpha] + \\[CapitalGamma] + \\[Pi]") == alpha + Gamma + pi
    assert to_mathematica(alpha * Gamma) == "\\[CapitalGamma]*\\[Alpha]"
    assert from_mathematica(to_mathematica(alpha**2 + Gamma)) == alpha**2 + Gamma
    assert from_mathematica("Gamma[5] + Zeta[3]") == 24 + zeta(3)
    with pytest.raises(UnsupportedInterchangeError):
        from_mathematica("Expand[(x + 1)^2]")
    with pytest.raises(UnsupportedInterchangeError):
        from_mathematica("1/x + Infinity")


def test_printing_large_sums_does_not_recurse_per_term():
    # Sums print as one n-ary node: a nested chain overflowed the stack beyond a few
    # thousand terms (printing a Groebner basis with parameters crashed).
    import wolfsymb as ws
    x, y = ws.symbols("x y")
    e = ws.expand((1 + x - y) ** 250)
    s = str(e)
    assert s.count(" - ") + s.count(" + ") == 31625 and ws.parse(s) == e
    assert "\\left" not in ws.latex(x - y) and ws.latex(x - 2 * y) == "x - 2 y"
    assert ws.to_mathematica((x + 1) ** 2 / (y - 2) - ws.I * x / 3) == "(x + 1)^2/(y - 2) - 1/3*I*x"
    assert ws.to_mathematica(x - (y + 1) ** 2) == "x - (y + 1)^2"
