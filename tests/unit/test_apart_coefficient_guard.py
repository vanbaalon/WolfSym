"""apart over a multivariate coefficient field: swell in the extended Euclid fails promptly with a coded budget
error (W10-16) instead of running to >1.5 GB inside an uninterruptible gcd; results that are cheap are unchanged."""
import time

import pytest

import wolfsymb as w

BLOWUP = (
    "((-4) + 3*x - x^2 - 4*x^3)/((-4 + 3*x - 3*x^2 + 2*x^3 + 3*x^4)*((1 - 4*x - x^2) + y)*((-2 + x) + sqrt(2)))"
    " + ((((-4) + x)/2) + 1)/((-4 + x + x^2) + sin(y))"
)


def test_coefficient_swell_is_a_coded_budget_error():
    x = w.symbol("x")
    t = time.process_time()
    with pytest.raises(Exception) as info:
        w.apart(w.parse(BLOWUP), x, budget=w.Budget(seconds=30))
    assert getattr(info.value, "code", "") == "E_BUDGET_EXPANSION"
    assert time.process_time() - t < 10


def test_small_parametric_apart_unchanged():
    x = w.symbol("x")
    r = w.apart(w.parse("1/((x + a)*(x + b))"), x)
    assert w.simplify(r - w.parse("1/((x + a)*(x + b))")) == 0
    r = w.apart(w.parse("(x^2 + y)/((x + 1)*(x^2 + sin(y)))"), x)
    assert w.simplify(r - w.parse("(x^2 + y)/((x + 1)*(x^2 + sin(y)))")) == 0
