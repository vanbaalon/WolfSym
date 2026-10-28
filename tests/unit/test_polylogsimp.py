"""Wave 7 (W7-5): dilogarithm symbol normal form, radical pairs in simplify, and the kernel e-graph stage."""
import mpmath
import pytest

import wolfsymb as w
from wolfsymb import _core
from wolfsymb.polylogsimp import polylog_normal_form
from wolfsymb.simplifyext import facts_for


def _num(e, x, t):
    v = w.evaluate(w.substitute(e, {x: w.rational(*t)}), backend="arb", digits=40)
    with mpmath.workdps(45):
        return mpmath.mpf(v.real), mpmath.mpf(v.imag)


def _same(a, b, x, points):
    for t in points:
        va, vb = _num(a, x, t), _num(b, x, t)
        with mpmath.workdps(45):
            assert abs(va[0] - vb[0]) < mpmath.mpf(10) ** -30 and abs(va[1] - vb[1]) < mpmath.mpf(10) ** -30


UNIT = ["x > 0", "x < 1"]
CASES = [
    ("polyLog(2, x) + polyLog(2, 1 - x) + log(x)*log(1 - x) - pi^2/6", UNIT, "0"),
    ("polyLog(2, x) + polyLog(2, -x) - polyLog(2, x^2)/2", UNIT, "0"),
    ("polyLog(2, -x) + polyLog(2, -1/x) + pi^2/6 + log(x)^2/2", ["x > 0"], "0"),
    ("polyLog(2, 1 - x) + polyLog(2, 1 - 1/x)", UNIT, "-log(x)^2/2"),                 # Landen
    ("polyLog(2, x/(x - 1)) + polyLog(2, x)", UNIT, "-log(1 - x)^2/2"),               # Landen
    ("polyLog(2, x) - polyLog(2, 1 - x) + log(x)*log(1 - x) - 2*polyLog(2, x) + pi^2/6", UNIT,
     "2*log(x)*log(1 - x)"),
]


@pytest.mark.parametrize("text,assume,expected", CASES)
def test_normal_form_identities(text, assume, expected):
    e = w.parse(text)
    r = polylog_normal_form(e, facts_for(assume))
    assert r is not None
    assert w.simplify(r - w.parse(expected)) == 0 or r == w.parse(expected)
    x = w.symbols("x")[0]
    _same(e, r, x, [(1, 3), (2, 7)] if assume == UNIT else [(1, 3), (5, 2)])


def test_normal_form_is_used_by_simplify():
    e = w.parse("polyLog(2, 1 - x) + polyLog(2, 1 - 1/x)")
    assert w.simplify(e, assumptions=UNIT) == w.parse("-log(x)^2/2")
    # an inversion of an argument > 1 on part of the domain: Li2 is not real there, nothing is done
    e = w.parse("polyLog(2, 2*x) + polyLog(2, 1/(2*x))")
    assert polylog_normal_form(e, facts_for(UNIT)) is None


def test_normal_form_refuses_without_domain_or_with_branch_points():
    e = w.parse("polyLog(2, x) + polyLog(2, 1 - x)")
    assert polylog_normal_form(e, facts_for(None)) is None             # no real interval for x
    assert polylog_normal_form(e, facts_for(["x > -1", "x < 1"])) is None   # the letter x changes sign
    assert polylog_normal_form(w.parse("polyLog(2, x*y) + polyLog(2, 1 - x*y)"),
                               facts_for(["x > 0", "x < 1", "y > 0", "y < 1"])) is None   # two variables


def test_normal_form_result_is_checked_numerically_against_input():
    x = w.symbols("x")[0]
    for text in ("polyLog(2, 1/(1 + x)) - polyLog(2, -x)", "polyLog(2, (1 - x)/2) + polyLog(2, (1 + x)/2)"):
        e = w.parse(text)
        r = polylog_normal_form(e, facts_for(["x > 0", "x < 1"]))
        assert r is not None
        _same(e, r, x, [(1, 5), (3, 4), (1, 2)])


def test_radical_pairs():
    assert w.simplify(w.parse("sqrt(3 - sqrt(5)) + sqrt(3 + sqrt(5))")) == w.parse("sqrt(10)")
    e = w.parse("sqrt((a + sqrt(a^2 - b^2))/2) + sqrt((a - sqrt(a^2 - b^2))/2)")
    assert w.simplify(e, assumptions=["a > b", "b > 0", "a > 0"]) == w.parse("sqrt(a + b)")
    e = w.parse("sqrt(x - 2*sqrt(x - 1)) + sqrt(x + 2*sqrt(x - 1))")
    assert w.simplify(e, assumptions=["x > 2"]) == w.parse("2*sqrt(x - 1)")
    # x in (1, 2): the sum is 2, not 2 sqrt(x - 1); without a sign for x - 2 nothing wrong may happen
    r = w.simplify(e, assumptions=["x > 1"])
    x = w.symbols("x")[0]
    for t in ((3, 2), (5, 1)):
        _same(r, e, x, [t])


def test_kernel_egraph_stage_matches_search_quality():
    for text in ("(x^3 - 27)/(x - 3)", "1/(x*(x + 3)) + 1/(3*(x + 3))", "3*m*w^2*(cos(t*w)^2 + sin(t*w)^2)/2",
                 "(x^2 - 9)/(x + 3) + sin(y)"):
        e = w.parse(text)
        a = _core.simplify(e, None, None, "leaf_count", 60.0, 200, 64, -160015)
        b = _core.simplify(e, None, None, "leaf_count", 60.0, 200, 64, -160015, egraph=1)
        assert "egraph" in b and b["egraph"][2] >= 1
        assert w.leaf_count(b["value"]) <= w.leaf_count(a["value"])
        assert w.together(b["value"] - a["value"]) == 0


# ------------------------------------------------------------------------------------------ weight 3 (W9-5)

CASES3 = [
    # Landen's three-term identity (Lewin 1981, 6.10)
    ("polyLog(3, x) + polyLog(3, 1 - x) + polyLog(3, 1 - 1/x)", UNIT,
     "zeta(3) + log(x)^3/6 + pi^2*log(x)/6 - log(x)^2*log(1 - x)/2"),
    # inversion (Lewin 6.6) on x > 0
    ("polyLog(3, -x) - polyLog(3, -1/x)", ["x > 0"], "-pi^2*log(x)/6 - log(x)^3/6"),
    # duplication
    ("polyLog(3, x^2) - 4*polyLog(3, x) - 4*polyLog(3, -x)", UNIT, "0"),
    ("polyLog(3, -x^2) - 4*polyLog(3, -x) - 4*polyLog(3, x) + polyLog(3, x^4)/4 - polyLog(3, -x^2)", UNIT,
     "polyLog(3, -x^2)"),
    # the other three-term identity
    ("polyLog(3, x/(x - 1)) + polyLog(3, 1 - x) + polyLog(3, x)", UNIT,
     "zeta(3) + log(1 - x)^3/6 + pi^2*log(1 - x)/6 - log(x)*log(1 - x)^2/2"),
    # numeric content in the letters (prime letter 2)
    ("polyLog(3, -2*x) - polyLog(3, -1/(2*x))", ["x > 0"], "-pi^2*log(2*x)/6 - log(2*x)^3/6"),
]


@pytest.mark.parametrize("text,assume,expected", CASES3)
def test_weight3_identities(text, assume, expected):
    e = w.parse(text)
    r = polylog_normal_form(e, facts_for(assume))
    assert r is not None
    x = w.symbols("x")[0]
    pts = [(1, 3), (2, 7), (5, 6)] if assume == UNIT else [(1, 3), (5, 2), (7, 1)]
    _same(e, r, x, pts)
    _same(r, w.parse(expected), x, pts)


def test_weight3_in_simplify():
    e = w.parse("polyLog(3, 1 - x) + polyLog(3, 1 - 1/x) + polyLog(3, x) - pi^2*log(x)/6 - log(x)^3/6")
    assert w.simplify(e, assumptions=UNIT) == w.parse("zeta(3) - log(x)^2*log(1 - x)/2")
    assert w.simplify(w.parse("polyLog(3, x) + polyLog(3, -x) - polyLog(3, x^2)/4"), assumptions=UNIT) == 0


def test_weight3_refuses_off_the_real_branch():
    # 1/(1 - x) > 1 on (0, 1): Li3 is not real there; a letter changing sign; no interval
    assert polylog_normal_form(w.parse("polyLog(3, 1/(1 - x)) - polyLog(3, 1 - x)"), facts_for(UNIT)) is None
    assert polylog_normal_form(w.parse("polyLog(3, x) + polyLog(3, 1 - x)"), facts_for(["x > -1", "x < 1"])) is None
    assert polylog_normal_form(w.parse("polyLog(3, x) + polyLog(3, 1 - x)"), facts_for(None)) is None
    # no point of the domain where every trilogarithm closes (Li3 at 1/3 has no closed form): nothing is returned
    e = w.parse("polyLog(3, x) + polyLog(3, 1 - x) + polyLog(3, 1 - 1/x)")
    assert polylog_normal_form(e, facts_for(["x > 1/3", "x < 2/5"])) is None
    # a rescaled argument: the constant closes at x = 3/2 (arguments 1/2, 1/2, -1)
    e = w.parse("polyLog(3, x/3) + polyLog(3, 1 - x/3) + polyLog(3, 1 - 3/x)")
    r = polylog_normal_form(e, facts_for(["x > 1", "x < 2"]))
    assert r is not None
    _same(e, r, w.symbols("x")[0], [(4, 3), (7, 4)])
