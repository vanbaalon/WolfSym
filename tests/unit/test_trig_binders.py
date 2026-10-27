"""trig_identity must not treat exp/trig of a bound variable (rootSum, sum, ...) as an independent variable."""
from wolfsymb import parse, simplify
from wolfsymb.trig import trig_identity
from wolfsymb.zerotest import is_zero


def test_rootsum_of_exp_is_not_zero():
    # sum over the roots r of z^3 - 2 of r exp(t r) / 3: zero only at t = 0
    e = parse("rootSum(z^3 - 2, z*exp(t*z)/3, z)")
    assert trig_identity(e) is None
    assert is_zero(e) is not True
    assert simplify(e) != 0


def test_quadratic_rootsum_is_not_zero():
    e = parse("rootSum(z^2 - 2, z*exp(t*z), z)")
    assert is_zero(e) is not True
    assert simplify(e) != 0


def test_free_trig_identities_still_hold():
    assert trig_identity(parse("sin(x)^2 + cos(x)^2 - 1")) is True
