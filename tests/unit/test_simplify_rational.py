"""The rational pipeline of simplify (W11-4): one C++ call for rational functions of plain symbols (simppipe.rational,
bindings/simplify_pipeline.cpp), the monomial exit of the search (cpp/tools/simplify.cpp, minimal_monomial) and the
sharper refine test for an empty assumption set (pipeline.cpp, refine_needed_plain). Each must give the results of the
general Python-driven path."""
import pytest

import wolfsymb as w
from wolfsymb import api, assumptions, simplifyext, simppipe

pytestmark = pytest.mark.skipif(not simppipe.RATIONAL or not simppipe.active(), reason="kernel without the rational pipeline")

RATIONAL = [
    "1/(x*(x + 3)) + 1/(3*(x + 3))", "(x^3 - 27)/(x - 3)", "(1/x + 1/3)/(1/x - 1/3)", "(x^2 - 16)/(x + 4)",
    "x/(x + y) + y/(x + y)", "(x + y)^3 - (x - y)^3", "3*m*w^2*(x^2 + 1)/(x^2 + 1)", "(x^2 + 2*x*y + y^2)/(x + y)",
    "1/x + 1/y + 1/z", "(x^4 - 1)/(x^2 + 1)", "2*x^2*y/(x*y^2)", "(x + 1)*(x - 1)*(x^2 + 1) - x^4", "1/(x - 2) - 1/(x + 2)",
    "(x*y + x*z)/(y + z)", "x^2/x - x", "(a + b)^2 - a^2 - b^2", "x*y/(x*y) + z", "-(x - y)/(y - x)", "(1/2)*x + (1/3)*x",
    "(x^2 - y^2)/(x - y)^2", "((x + 1)^2 - 1)/x", "1/(1 + 1/(1 + 1/x))",
]


@pytest.mark.parametrize("text", RATIONAL)
def test_rational_pipeline_matches_general_path(text):
    e = w.parse(text)
    simplifyext.memo_clear()
    fast = w.simplify(e)
    simplifyext.memo_clear()
    saved = simppipe.RATIONAL
    simppipe.RATIONAL = False
    try:
        general = w.simplify(e)
    finally:
        simppipe.RATIONAL = saved
    assert fast == general
    assert api.leaf_count(fast) <= api.leaf_count(e)


def test_monomial_results():
    simplifyext.memo_clear()
    assert str(w.simplify(w.parse("1/(6*(x + 6)) + 1/(x*(x + 6))"))) == "1 / (6 * x)"
    assert str(w.simplify(w.parse("3*m*w^2*(cos(t*w)^2 + sin(t*w)^2)"))) == "3 * m * w^2"
    assert str(w.simplify(w.parse("(sqrt(x) - sqrt(6))*(sqrt(6) + sqrt(x))"))) == "x - 6"


@pytest.mark.parametrize("text, assumptions_arg", [("x/(x + 1) + 1/(x + 1)", ["x > 0"]), ("sqrt(x)*sqrt(x) + y", None),
                                                    ("log(exp(y)) + x/x", None), ("abs(x)*abs(x)/x", None)])
def test_ineligible_inputs_take_the_general_path(text, assumptions_arg):
    e = w.parse(text)
    simplifyext.memo_clear()
    a = w.simplify(e, assumptions=assumptions_arg)
    simplifyext.memo_clear()
    saved = simppipe.RATIONAL
    simppipe.RATIONAL = False
    try:
        b = w.simplify(e, assumptions=assumptions_arg)
    finally:
        simppipe.RATIONAL = saved
    assert a == b


def test_symbol_with_assumption_flag_is_not_rational_pipeline():
    p = w.symbol("p", positive=True)
    e = (p**2 - 9) / (p - 3)
    simplifyext.memo_clear()
    a = w.simplify(e)
    simplifyext.memo_clear()
    saved = simppipe.RATIONAL
    simppipe.RATIONAL = False
    try:
        b = w.simplify(e)
    finally:
        simppipe.RATIONAL = saved
    assert a == b == p + 3


# -- refine_needed_plain: a sharper test than refine_needed when there are no facts, never missing a change ---------------
PLAIN = ["log(exp(y)) + x/x", "log(x + 1)", "abs(x)*y", "log(x*y)", "log(x^2)", "abs(x^2 + 1)", "log(exp(x + y))", "exp(log(x))",
         "sqrt(x^2)", "abs(abs(x))", "log(2*x)", "log(2)", "abs(-3)", "re(x) + 1", "log(exp(3))", "abs(pi)*x", "log(abs(x))"]


@pytest.mark.parametrize("text", PLAIN)
def test_refine_needed_plain_is_sound(text):
    e = w.parse(text)
    facts = assumptions.current_assumptions()
    if simplifyext.refine_needed_plain(e):
        return
    assert assumptions._refine(e, facts) == e


def test_refine_needed_plain_flags():
    assert not simplifyext.refine_needed_plain(w.parse("log(exp(y)) + x"))
    assert simplifyext.refine_needed(w.parse("log(exp(y)) + x"))
    assert simplifyext.refine_needed_plain(w.parse("sqrt(x^2)"))
    p = w.symbol("p", positive=True)
    assert simplifyext.refine_needed_plain(api.log(p) + 1)      # a flagged symbol: the facts of the symbol itself apply
