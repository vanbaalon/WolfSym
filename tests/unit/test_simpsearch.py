"""Second stage of simplify: rule-database moves and equivalence cancellation (plan C3 part 4)."""
import pytest

import wolfsymb as w
from wolfsymb import parse, simplify, full_simplify
from wolfsymb.assumptions import assuming


def test_sqrt_pair_cancels_under_assumptions():
    e = parse("sqrt((1 + b)/(1 - b)) - (1 + b)/sqrt(1 - b^2)")
    assert simplify(e, assumptions="b > 0 && b < 1") == 0
    # since W6-4 the expanding rule sqrtQuotientPositive (simprules_data) proves it without the search moves as well
    assert simplify(e, assumptions="b > 0 && b < 1", moves=False) == 0


def test_no_cancellation_without_assumptions():
    # the two terms differ for b outside (-1, 1) or b < 0: nothing may be dropped
    e = parse("sqrt((1 + b)/(1 - b)) - (1 + b)/sqrt(1 - b^2)")
    assert simplify(e) != 0


def test_gamma_family_pairs():
    with assuming("a > 0 && b > 0"):
        assert full_simplify(parse("beta(a, b) - beta(b, a)")) == 0
        assert full_simplify(parse("beta(a+1, b) + beta(a, b+1) - beta(a, b)")) == 0


def test_erfc_reflection_and_minus_one_power():
    assert full_simplify(parse("erfc(-x) + erfc(x)")) == 2
    with assuming("element(n, integers)"):
        assert simplify(parse("(-1)^n*(-1)^n")) == 1


def test_expanding_rule_move_then_cancel():
    e = parse("A*cos(w*t) + B*sin(w*t) - sqrt(A^2 + B^2)*cos(w*t - atan(B/A))")
    with assuming("A > 0 && B > 0 && element(w, reals) && element(t, reals)"):
        assert full_simplify(e) == 0


def test_never_larger_and_not_wrong_numerically():
    e = parse("sin(x)^2 + y")
    r = simplify(e)
    assert w.leaf_count(r) <= w.leaf_count(e)
    assert simplify(parse("sqrt(2) - sqrt(3)")) != 0     # numerically small is not zero
