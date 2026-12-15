"""PolyLogTools- and HyperInt-style tools: graph polynomials, polynomial reduction, Lyndon words, trailing zeros,
classical polylogarithms, the symbol projector, antipode and cobracket (cpp/feynman/graph, cpp/polylog/mpltools,
cpp/symbols/cobracket)."""
import itertools

import wolfsymb as ws
from wolfsymb import citations, parse
from wolfsymb.feynman_graph import (forest_polynomial, graph_polynomial, is_linearly_reducible,
                                    linear_reducible_orders, polynomial_reduction, second_polynomial)
from wolfsymb.mpl_tools import extract_zeros, is_lyndon, lyndon_decompose, lyndon_factorization, to_classical
from wolfsymb.symbol_calculus import antipode, cobracket, is_classical, nonclassical_components, product_projector, symbol_of

box = [(1, 2), (2, 3), (3, 4), (4, 1)]
kite = [(1, 2), (2, 4), (1, 3), (3, 4), (2, 3)]


def same(a, b):
    return str(ws.expand(a - b)) == "0"


def test_graph_polynomials():
    assert same(graph_polynomial(box), parse("x1 + x2 + x3 + x4"))
    phi = second_polynomial(box, momenta={1: "p1", 2: "p2", 3: "p3", 4: "-p1-p2-p3"},
                            kinematics={"p1^2": 0, "p2^2": 0, "p3^2": 0, "p1*p2": "s/2", "p2*p3": "t/2", "p1*p3": "-(s+t)/2"})
    assert same(phi, parse("s*x2*x4 + t*x1*x3"))
    sun = [(1, 2)] * 3
    assert same(graph_polynomial(sun), parse("x1*x2 + x1*x3 + x2*x3"))
    phi = second_polynomial(sun, momenta={1: "p", 2: "-p"}, kinematics={"p^2": "q2"}, masses=["m"] * 3)
    assert same(phi, parse("q2*x1*x2*x3 + m^2*(x1 + x2 + x3)*(x1*x2 + x1*x3 + x2*x3)"))
    # the kite: 8 spanning trees; psi has degree 2 (loops), phi degree 3
    psi = graph_polynomial(kite)
    assert len(str(psi).split("+")) == 8
    # forests with vertices 1 and 3 in different trees
    assert same(forest_polynomial(box, [[1], [3]]), parse("(x1 + x2)*(x3 + x4)"))


def test_polynomial_reduction_and_orders():
    red = polynomial_reduction(["1 + x1 + x2", "1 + x1 + x1*x2"], ["x1", "x2"])
    assert {str(p) for p in red[(parse("x1"),)]} == {"x2", "x2 + 1", "x2 + 2"}
    assert red[(parse("x1"), parse("x2"))] == []
    # non-linear in x1: x1 cannot be first
    assert polynomial_reduction(["x1^2 + x2"], ["x1", "x2"], fubini=False)[(parse("x1"),)] is None
    psi = graph_polynomial(kite)
    phi = second_polynomial(kite, momenta={1: "p", 4: "-p"}, kinematics={"p^2": 1})
    P = [ws.substitute(f, {parse("x5"): 1}) for f in (psi, phi)]
    orders = linear_reducible_orders(P, ["x1", "x2", "x3", "x4"], 0)
    assert len(orders) >= 1 and is_linearly_reducible(P, ["x1", "x2", "x3", "x4"])
    for o in orders:
        assert sorted(map(str, o)) == ["x1", "x2", "x3", "x4"]


def test_lyndon():
    assert is_lyndon([0, 0, 1]) and not is_lyndon([1, 0]) and not is_lyndon([0, 0])
    assert lyndon_factorization([1, 0, 1, 0, 0]) == [(1,), (0, 1), (0,), (0,)]
    assert same(lyndon_decompose(parse("hpl(x, 1, 0, 0)")),
                parse("hpl(x, 0, 0, 1) - log(x)^2*log(1 - x)/2 - hpl(x, 0, 1)*log(x)"))
    # the decomposition is an identity: every word of weight <= 4 in {0, 1, -1}, checked numerically
    x0 = parse("3/10")
    for n in range(2, 5):
        for w in itertools.product((0, 1, -1), repeat=n):
            e = parse("hpl(x, %s)" % ", ".join(map(str, w)))
            d = lyndon_decompose(e)
            a = complex(ws.evaluate(ws.substitute(e, {parse("x"): x0}), backend="arb", digits=20))
            b = complex(ws.evaluate(ws.substitute(d, {parse("x"): x0}), backend="arb", digits=20))
            assert abs(a - b) < 1e-15, w
    assert same(lyndon_decompose(parse("mpl(z, b, a)"), [parse("a"), parse("b")]), parse("mpl(z, a)*mpl(z, b) - mpl(z, a, b)"))


def test_trailing_zeros_and_classical():
    assert same(extract_zeros(parse("mpl(z, a, 0, 0)")), parse("log(z)^2*mpl(z, a)/2 - log(z)*mpl(z, 0, a) + mpl(z, 0, 0, a)"))
    d = parse("mpl(z, 2, 0, 0)") - extract_zeros(parse("mpl(z, 2, 0, 0)"))
    v = complex(ws.evaluate(ws.substitute(d, {parse("z"): parse("7/10")}), backend="arb", digits=20))
    assert abs(v) < 1e-15
    assert same(to_classical(parse("mpl(z, 0, 0, a)")), parse("-polyLog(3, z/a)"))
    assert same(to_classical(parse("hpl(x, 0, 0, 1) + hpl(x, 0, -1)")), parse("polyLog(3, x) - polyLog(2, -x)"))


def test_symbol_lie_coalgebra():
    assert str(product_projector(symbol_of(parse("polyLog(2, x)*log(y)")))) == "0"
    s = symbol_of(parse("polyLog(3, x)"))
    P = product_projector(s)
    assert same(product_projector(P), P)  # a projector
    assert same(P, parse("SB(x, 1 - x, x)/3 - SB(1 - x, x, x)/3"))
    assert same(antipode(antipode(s)), s)
    assert is_classical(parse("polyLog(4, x)")) and is_classical(parse("polyLog(2, x)^2"))
    assert nonclassical_components(symbol_of(parse("mpl(1, 0, 1/x, 0, 1/(x*y))"))) == [2]
    assert str(cobracket(symbol_of(parse("polyLog(4, x)")), 2)) == "0"


def test_citations_of_the_new_tools():
    with citations.track() as c:
        graph_polynomial(box)
        linear_reducible_orders(["1 + x1 + x2"], ["x1", "x2"])
        lyndon_decompose(parse("hpl(x, 1, 0)"))
        is_classical(parse("polyLog(4, x)"))
    assert {"Panzer2015HyperInt", "Brown2009periods", "DuhrDulat2019PolyLogTools", "Radford1979", "GSVV2010"} <= set(c.keys)


def test_li_g_nielsen_and_coproduct_components():
    from wolfsymb.mpl_tools import g_to_li, li_to_g
    from wolfsymb.symbol_calculus import coproduct_component
    e = parse("mpl(z, 0, a, 0, 0, b)")
    L = g_to_li(e)
    assert str(L) == "multiPolyLog(3, 2, a / b, z / a)"
    vals = {parse("z"): parse("1/3"), parse("a"): parse("-2"), parse("b"): parse("-5/3")}
    v = lambda x: complex(ws.evaluate(ws.substitute(x, vals), backend="arb", digits=20))
    assert abs(v(e) - v(L)) < 1e-16 and abs(v(e) - v(li_to_g(L))) < 1e-16
    N = g_to_li(parse("mpl(z, 0, a, a)"))
    assert "nielsenPolyLog" in str(N) and abs(v(N) - v(parse("mpl(z, 0, a, a)"))) < 1e-16
    s12 = complex(ws.evaluate(parse("nielsenPolyLog(1, 2, 1/2)"), backend="arb", digits=20)).real
    assert abs(s12 - 0.094753004230127705722) < 1e-15  # zeta(3)/8 - log(2)^3/6
    assert str(ws.api.from_mathematica("PolyLog[1, 2, x] + MultiPolyLog[{1, 2}, {x, y}]")) == \
        "multiPolyLog(1, 2, x, y) + nielsenPolyLog(1, 2, x)"
    assert same(coproduct_component(parse("polyLog(4, x)"), [1, 1, 2]), parse("-CT(log(1 - x), log(x), log(x)^2)/2"))
    assert same(coproduct_component(parse("polyLog(3, x)"), [2, 1]), parse("CT(hpl(x, 0, 1), log(x))"))
