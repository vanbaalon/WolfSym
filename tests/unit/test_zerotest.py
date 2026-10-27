import pytest

from wolfsymb import api, parse
from wolfsymb.zerotest import equivalent, is_zero, zero_test


@pytest.mark.parametrize("s", [
    "log(2)+log(3)-log(6)", "exp(I*pi)+1", "sqrt(2)+sqrt(3)-sqrt(5+2*sqrt(6))",
    "sqrt(3+2*sqrt(2))-1-sqrt(2)", "(1+sqrt(2))^(1/3)*(sqrt(2)-1)^(1/3)-1",
    "log(sqrt(2)+1)+log(sqrt(2)-1)", "gamma(1/2)^2-pi", "atan(1)+atan(2)+atan(3)-pi",
    "sinh(1)-(exp(1)-exp(-1))/2", "sin(pi/5)^2-(5-sqrt(5))/8"])
def test_true(s):
    assert is_zero(parse(s)) is True


@pytest.mark.parametrize("s", [
    "pi-355/113", "exp(pi*sqrt(163))-640320^3-744", "exp(pi)-exp(pi)*(1+10^(-60))", "zeta(3)-pi",
    "sin(1)-cos(1)"])
def test_false_certified(s):
    assert is_zero(parse(s)) is False


def test_unknown_and_rungs():
    assert is_zero(parse("f(x)")) is None
    assert zero_test(parse("sqrt(2)+sqrt(3)-sqrt(5+2*sqrt(6))"))[1] == "algebraic"
    assert zero_test(parse("log(sqrt(2)+1)+log(sqrt(2)-1)"))[1] == "calcium"


def test_never_true_on_numerics():
    # 1e-40 differs from zero but only an enclosure at low precision would call it zero
    d = parse("exp(1)^(10^(-3)) - 1 - 10^(-3)")  # nonzero, tiny-ish
    assert is_zero(d) is not True
    assert is_zero(parse("exp(pi)-23")) is False


def test_equivalent_and_script():
    assert equivalent(parse("sqrt(2)*sqrt(3)"), parse("sqrt(6)")) is True
    assert equivalent(parse("pi"), parse("22/7")) is False
    from wolfsymb import script
    assert script.run_text("isZero(log(2)+log(3)-log(6))") is not None
