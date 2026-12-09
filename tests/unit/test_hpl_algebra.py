"""HPL algebra and single-valued HPLs (wolfsymb.hpl_algebra; C++ cpp/polylog/hplalg)."""

from wolfsymb import api, parse, symbols
from wolfsymb.hpl_algebra import at_one, series, shuffle_expand, svhpl, transform

x, z = symbols("x z")


def same(a, b):
    return api.expand(api.zeta_reduce(a - b)) == 0


def test_algebra():
    assert same(shuffle_expand(parse("hpl(x, 0)*hpl(x, 0, 1)")), parse("2*hpl(x, 0, 0, 1) + hpl(x, 0, 1, 0)"))
    assert same(at_one([0, 1, 0]), parse("-2*zeta(3)"))
    assert same(transform([1, 0], x, "1-x"), parse("hpl(x, 0, 1) - zeta(2)"))
    assert same(transform([0], x, "(1-x)/(1+x)"), parse("-hpl(x, 1) - hpl(x, -1)"))
    assert same(series([0, 1], x, 3), parse("x + x^2/4 + x^3/9"))


def test_svhpl():
    assert same(svhpl([0, 1], z), parse("hpl(z, 0, 1) + hpl(conjugate(z), 1, 0) + hpl(z, 0)*hpl(conjugate(z), 1)"))
    v = api.evaluate(api.substitute(svhpl([0, 1, 0], z), {z: parse("1/3 + I/2")}), backend="arb", digits=15)
    assert abs(complex(v) - (-1.7809441631775451)) < 1e-12
