"""Gamma ratio, shift, reflection and duplication reduction (wolfsymb.gammasimp), checked against Arb."""

import pytest

import wolfsymb as ws
from wolfsymb.gammasimp import gamma_simplify as G

P = ws.parse
x, y, a, b = (ws.symbol(s) for s in "xyab")
n = ws.symbol("n", integer=True, positive=True)
m = ws.symbol("m", integer=True)


def gam(e):
    """factorial, binomial, beta and pochhammer written through Gamma (they have no numerical evaluator)."""
    if not e.args or e.kind not in ("add", "mul", "pow", "call"):
        return e
    args = [gam(t) for t in e.args]
    if e.kind == "call":
        G_ = ws.gamma
        if e.name == "factorial":
            return G_(args[0] + 1)
        if e.name == "binomial":
            return G_(args[0] + 1) / (G_(args[1] + 1) * G_(args[0] - args[1] + 1))
        if e.name == "beta":
            return G_(args[0]) * G_(args[1]) / G_(args[0] + args[1])
        if e.name == "pochhammer":
            return G_(args[0] + args[1]) / G_(args[0])
    return ws.rebuild(e, args)


def close(e1, e2, pts, digits=30):
    e1, e2 = gam(e1), gam(e2)
    """Both expressions agree at the given points to 25 digits (certified balls)."""
    syms = sorted(ws.free_symbols(e1) | ws.free_symbols(e2), key=str)
    for pt in pts:
        sub = dict(zip(syms, pt))
        v1 = ws.evaluate(e1, sub, backend="arb", digits=digits)
        v2 = ws.evaluate(e2, sub, backend="arb", digits=digits)
        assert abs(complex(v1.real) - complex(v2.real)) < 1e-20 * (1 + abs(complex(v2.real)))
        assert abs(float(v1.imag or 0) - float(v2.imag or 0)) < 1e-18


PTS = [(ws.rational(7, 3),), (ws.rational(-9, 4),), (ws.rational(11, 5),)]


@pytest.mark.parametrize("src, expected", [
    ("Gamma(x+1)/Gamma(x)", "x"),
    ("Gamma(x+3)/Gamma(x+1)", "(x+1)*(x+2)"),
    ("Gamma(x)/Gamma(x+2)", "1/(x*(x+1))"),
    ("Gamma(x+1)^2/Gamma(x)^2", "x^2"),
    ("Gamma(x+2)/Gamma(x+1)+1", "x+2"),
    ("factorial(m)/factorial(m-2)", "m*(m-1)"),
    ("beta(x,2)", "1/(x*(x+1))"),
    ("binomial(m,2)", "m*(m-1)/2"),
    ("Gamma(2*x)/(Gamma(x)*Gamma(x+1/2))", "2^(2*x-1)/sqrt(pi)"),
])
def test_ratios_equal_and_reduced(src, expected):
    e = P(src)
    r = G(e)
    assert ws.equivalent(r, P(expected))
    assert not ws.free_symbols(r) - ws.free_symbols(e)
    close(e, r, PTS)


def test_factorial_ratio_exact_in_n():
    assert ws.equivalent(G(P("factorial(m+1)/factorial(m-1)")), P("m*(m+1)"))


def test_symbolic_integer_shift_is_pochhammer():
    e = ws.gamma(x + n) / ws.gamma(x)
    r = G(e)
    assert r.name == "pochhammer" and list(r.args) == [x, n]
    assert G(ws.gamma(x) / ws.gamma(x + n)) == 1 / r
    assert G(ws.gamma(x + n + 1) / ws.gamma(x)).args[1] == n + 1
    # a non-integer symbol is left alone
    mm = ws.symbol("mm")
    e2 = ws.gamma(x + mm) / ws.gamma(x)
    assert G(e2) == e2


def test_reflection():
    r = G(ws.gamma(x) * ws.gamma(1 - x))
    assert r == ws.pi / ws.sin(ws.pi * x)
    r2 = G(P("Gamma(1/2+x)*Gamma(1/2-x)"))
    assert r2 == ws.pi / ws.cos(ws.pi * x)
    close(P("Gamma(x)*Gamma(1-x)"), ws.pi / ws.sin(ws.pi * x), PTS)
    close(P("Gamma(1/2+x)*Gamma(1/2-x)"), r2, PTS)
    # shifted reflection: Gamma(x) Gamma(2-x) = (1-x) pi / sin(pi x)
    r3 = G(ws.gamma(x) * ws.gamma(2 - x))
    close(ws.gamma(x) * ws.gamma(2 - x), r3, PTS)
    assert "Gamma" not in str(r3)
    # opposite exponents are not a reflection pair
    e = ws.gamma(x) / ws.gamma(1 - x)
    assert G(e) == e


def test_duplication():
    e = ws.gamma(x) * ws.gamma(x + ws.rational(1, 2))
    r = G(e)
    assert r == 2 ** (1 - 2 * x) * ws.sqrt(ws.pi) * ws.gamma(2 * x)
    close(e, r, PTS)
    # two half-integers apart
    e = ws.gamma(x) * ws.gamma(x + ws.rational(3, 2))
    close(e, G(e), PTS)
    assert "Gamma(x)" not in str(G(e))


def test_beta_collect():
    e = ws.gamma(a) * ws.gamma(b) / ws.gamma(a + b)
    assert G(e) == e                      # off by default
    r = G(e, beta=True)
    assert r.name == "beta" and list(r.args) == [a, b]
    # no change when the Gamma form is smaller or equal
    assert G(ws.gamma(a) * ws.gamma(b), beta=True) == ws.gamma(a) * ws.gamma(b)


def test_collect_by_class_in_larger_expression():
    e = y * ws.gamma(x + 2) / (ws.gamma(x) * a) + ws.gamma(x + 1) / ws.gamma(x)
    r = G(e)
    assert "Gamma" not in str(r)
    assert ws.equivalent(r, y * x * (x + 1) / a + x)


def test_two_classes_do_not_mix():
    e = ws.gamma(x + 1) / ws.gamma(y)
    assert G(e) == e
    e = ws.gamma(x + ws.rational(1, 2)) / ws.gamma(x)
    assert G(e) == e


def test_polygamma_shift():
    e = P("polygamma(0, x+1) - polygamma(0, x)")
    assert ws.equivalent(G(e), 1 / x)
    e = P("polygamma(1, x+2) - polygamma(1, x)")
    r = G(e)
    close(e, r, PTS)
    assert "polygamma" not in str(r)
    e = P("polygamma(0, x+1)")      # a lone polygamma is not rewritten
    assert G(e) == e


def test_poles_are_not_dropped_silently():
    r = ws.simplify(ws.gamma(x + 1) / ws.gamma(x), report=True)
    assert r["value"] == x
    text = " ".join(str(c) for c in r["required_conditions"])
    assert "x + 1" in text and "fractionalPart" in text       # the poles of both input factors are listed
    rep = G(ws.gamma(x + 1) / ws.gamma(x), report=True)
    assert rep["removable"] and any("x not in" in c for c in rep["conditions"])


def test_simplify_option_and_default():
    e = ws.gamma(x + 1) / ws.gamma(x)
    assert ws.simplify(e) == x
    assert ws.simplify(e, gamma=False) == e
    assert ws.full_simplify(e) == x


def test_no_gamma_means_untouched():
    e = (x ** 2 - 1) / (x - 1)
    assert G(e) == e


# ---------------------------------------------------------------- symbolic-n ratios and collapsing sums (W3-2)

def _under(text, cond):
    from wolfsymb.assumptions import assuming
    with assuming(cond):
        return G(P(text))


@pytest.mark.parametrize("text,expected", [
    ("pochhammer(1, n) - factorial(n)", "0"),
    ("pochhammer(1/2, n) / pochhammer(3/2, n)", "1/(2*n+1)"),
    ("binomial(2*n, n) / binomial(2*n - 2, n - 1)", "(4*n-2)/n"),
    ("Gamma(n+3)/Gamma(n)", "n*(n+1)*(n+2)"),
])
def test_symbolic_integer_shifts(text, expected):
    out = _under(text, "element(n, Integers) && n > 0")
    assert ws.expand(ws.together(out - P(expected))) == 0


@pytest.mark.parametrize("text", ["beta(a, b) - beta(b, a)", "beta(a+1, b) + beta(a, b+1) - beta(a, b)"])
def test_beta_sums_collapse(text):
    assert G(P(text)) == 0


def test_beta_numeric_nonzero_untouched():
    e = P("beta(a, b) - beta(a, b + 1)")
    assert G(e) != 0
