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


# -- W6-11: plateau patience and the fast paths (results must equal the full pipeline's) -------------------------------

def test_patience_auto_plateau_and_fixed_patience():
    from wolfsymb.simplifyext import kernel_patience, memo_clear
    e = parse("(s - M^2)/((s - M^2)^2 + 9*M^2) + 3*M^2/((s - M^2)^2 + 9*M^2)")
    memo_clear()
    auto = simplify(e, report=True)
    fixed = simplify(e, patience=50, report=True)
    assert auto["value"] == fixed["value"]
    assert auto["status"] == "plateau" and fixed["status"] == "stalled"
    assert auto["states"] < fixed["states"]
    assert simplify(e, patience=50) == fixed["value"]          # an integer is the fixed rule
    assert kernel_patience(50) == 50 and kernel_patience(0) == 0 and kernel_patience(-3) == 0
    assert kernel_patience("auto", parse("x/(x + 1)")) == -160015       # rational: plateau max(16, 1.5 s)
    assert kernel_patience("auto", parse("sin(x) + 1")) == -1015        # else: max(8, leaf count, 1.5 s)
    import pytest
    with pytest.raises(ValueError):
        kernel_patience("long")


def test_trig_constants_without_search():
    from wolfsymb.simplifyext import trig_constant
    from wolfsymb.trig import NOT_CONSTANT, fourier_constant
    assert simplify(parse("sin(x)^2 + cos(x)^2 + 3")) == 4
    assert simplify(parse("5*cos(x)^2 + 5*sin(x)^2")) == 5
    assert simplify(parse("cosh(x)^2 - sinh(x)^2 + 2")) == 3
    assert simplify(parse("(1 - cos(2*x))/(3*sin(x)^2)")) == parse("2/3")
    assert trig_constant(parse("(cosh(x)^2 - 1)/sinh(x)^2")) == 1
    assert fourier_constant(parse("sin(x)^2")) is NOT_CONSTANT
    assert fourier_constant(parse("sin(x)/cos(x)")) is NOT_CONSTANT    # a quotient: forms not proportional
    assert fourier_constant(parse("sin(sqrt(x))^2 + cos(sqrt(x))^2")) == 1   # an atom as argument is fine
    assert trig_constant(parse("sin(x)^2 + cos(y)^2")) is None


def test_zero_test_point_filter():
    from wolfsymb.zerotest import is_zero, point_nonconstant, point_nonzero, proved_zero
    assert point_nonzero(parse("x + sin(y) - 3"))
    assert not point_nonzero(parse("sin(x)^2 + cos(x)^2 - 1"))     # zero: never claimed nonzero
    assert proved_zero(parse("sin(x)^2 + cos(x)^2 - 1")) == (is_zero(parse("sin(x)^2 + cos(x)^2 - 1")) is True)
    assert not proved_zero(parse("x + 1"))
    assert point_nonconstant(parse("sin(x)"))
    assert not point_nonconstant(parse("sin(x)^2 + cos(x)^2"))
