"""Series, asymptotics, limits, derivatives and the kernel entry point."""

from fractions import Fraction

import pytest

import wolfsymb as ws
from wolfsymb import (
    EulerGamma,
    I,
    Indeterminate,
    Unknown,
    asymptotic,
    atan,
    cos,
    derivatives_at,
    diff,
    exp,
    expand,
    function,
    gamma,
    gradient,
    hessian,
    jacobian,
    limit,
    log,
    oo,
    pi,
    rational,
    run,
    series,
    sin,
    sqrt,
    symbols,
    tan,
    zeta,
    zoo,
)
from wolfsymb.errors import UnsupportedDomainError, WolfSymbError

x, y, u, a, g = symbols("x y u alpha g")


def test_basic_series():
    s = series(sin(x) / x, x, 0, 6)
    assert repr(s) == "1 - x^2 / 6 + x^4 / 120 - x^6 / 5040 + O(x^7)"
    assert s.truncate() == 1 - x**2 / 6 + x**4 / 120 - x**6 / 5040
    assert s.coefficient(4) == rational(1, 120)
    assert s.terms()[0] == (Fraction(0), 1)
    assert s.remainder_exponent == 7
    assert series(1 / (1 - x), x, 0, 3).truncate() == 1 + x + x**2 + x**3
    assert series(tan(x), x, 0, 7).coefficient(7) == rational(17, 315)
    assert series(atan(x), x, 0, 5).truncate() == x - x**3 / 3 + x**5 / 5


def test_cancellation_needs_no_order_guess():
    assert series((sin(x) - x) / x**3, x, 0, 2).truncate() == -rational(1, 6) + x**2 / 120
    assert series(1 / sin(x) ** 2 - 1 / x**2, x, 0, 2).truncate() == rational(1, 3) + x**2 / 15


def test_laurent_puiseux_log():
    assert series(exp(x) / x**2, x, 0, 1).truncate() == x**-2 + 1 / x + rational(1, 2) + x / 6
    s = series(sqrt(x + x**2), x, 0, 3)
    assert s.den == 2 and s.truncate() == sqrt(x) + x ** rational(3, 2) / 2 - x ** rational(5, 2) / 8
    assert series(x**x, x, 0, 2).truncate() == 1 + x * log(x) + x**2 * log(x) ** 2 / 2


def test_symbolic_and_asymptotic():
    s = series((1 + I / (2 * u)) ** a, u, oo, 2)
    assert expand(s.truncate()) == expand(1 + I * a / (2 * u) - a * (a - 1) / (8 * u**2))
    assert series(1 / (g + x), x, 0, 2).truncate() == 1 / g - x / g**2 + x**2 / g**3
    assert series(sqrt(x**2 + 1), x, oo, 3).truncate() == x + 1 / (2 * x) - 1 / (8 * x**3)
    assert series(log(x + 1), x, oo, 2).truncate() == log(x) + 1 / x - 1 / (2 * x**2)
    assert asymptotic(sqrt(x**2 + x), x, terms=2) == x + rational(1, 2)
    assert series(x * exp(-x), x, oo, 0).prefactor == exp(-x)


def test_special_functions():
    t = series(gamma(1 + x), x, 0, 2).truncate()    # the Gamma hook writes zeta(2)/2 as pi^2/12
    assert t == 1 - EulerGamma * x + (EulerGamma**2 / 2 + pi**2 / 12) * x**2
    assert series(gamma(x), x, 0, 0).truncate() == 1 / x - EulerGamma
    f = function("f", 1)
    s = series(f(x), x, 0, 2)
    assert s.coefficient(1) == diff(f(x), x).head(ws.number(0))


def test_terms_and_arithmetic():
    assert series(sin(x), x, terms=3).truncate() == x - x**3 / 6 + x**5 / 120
    s, t = series(exp(x), x, 0, 5), series(sin(x), x, 0, 5)
    assert (s * t).truncate() == series(exp(x) * sin(x), x, 0, 5).truncate()
    assert (1 / t).truncate() == series(1 / sin(x), x, 0, 3).truncate()
    assert s.diff().truncate() == series(exp(x), x, 0, 4).truncate()
    assert (s + 1).coefficient(0) == 2
    assert (t**2).truncate() == series(sin(x) ** 2, x, 0, 6).truncate()


def test_series_text_forms():
    s = series(exp(x) / x, x, 0, 2)
    assert s.to_text("mathematica") == "SeriesData[x, 0, {1, 1, 1/2, 1/6}, -1, 3, 1]"
    assert s.to_text("core") == "(+ (^ x -1) 1 (* 1/2 x) (* 1/6 (^ x 2)) (O (^ x 3)))"
    with ws.syntax("mathematica"):
        assert repr(series(exp(x), x, 0, 2)) == "SeriesData[x, 0, {1, 1, 1/2}, 0, 3, 1]"


def test_limits():
    assert limit(sin(x) / x, x, 0) == 1
    assert limit((1 + 1 / x) ** x, x, oo) == exp(1)
    assert limit(x * log(x), x, 0, "+") == 0
    assert limit(sqrt(x**2 + x) - x, x, oo) == rational(1, 2)
    assert limit(x**5 * exp(-x), x, oo) == 0
    assert limit((x**2 - 1) / (x - 1), x, 1) == 2
    assert limit(1 / x, x, 0) is Indeterminate
    assert limit(1 / x, x, 0, "+") is oo
    assert limit(1 / x, x, 0, "-") is -oo
    assert limit(log(x), x, 0, "+") is -oo
    assert limit(exp(x) / x**10, x, oo) is oo
    assert limit(x**3 - x, x, -oo) is -oo
    assert limit(I / x**2, x, 0) == ws.DirectedInfinity(I)  # Mathematica: DirectedInfinity[I]
    assert limit(sin(1 / x), x, 0) is Indeterminate  # oscillates: the limit does not exist
    assert limit(sin(x) ** 2 + cos(x) ** 2, x, oo) is Unknown  # no claim for two oscillations
    assert repr(oo) == "oo" and -(-oo) is oo


def test_derivatives():
    f = x**3 * sin(y)
    assert gradient(f, [x, y]) == [3 * x**2 * sin(y), x**3 * cos(y)]
    assert hessian(f, [x, y])[0][1] == 3 * x**2 * cos(y)
    assert jacobian([x * y, x + y], [x, y]) == [[y, x], [1, 1]]
    assert derivatives_at(exp(2 * x), x, 0, 4) == [1, 2, 4, 8, 16]
    assert derivatives_at(sin(x), x, pi, 3) == [0, -1, 0, 1]


def test_run_facet_and_mathematica():
    assert repr(run("series[x -> 0](exp(x)/x) @ need(order(2))")) == \
        "1 / x + 1 + x / 2 + x^2 / 6 + O(x^3)"
    assert run("lim[x -> inf]((1 + 1/x)^x)") == exp(1)
    assert run("lim[x -> 0](1/x) @ from(above)") is oo
    assert run("normal(series[x -> 0](exp(x)) @ need(order(2)))") == 1 + x + x**2 / 2
    assert run("expand((x + 1)^2) + together(1/x + 1/y)") == x**2 + 2 * x + 1 + (x + y) / (x * y)
    assert run("Series[Sin[x]/x, {x, 0, 4}]", "mathematica").truncate() == 1 - x**2 / 6 + x**4 / 120
    assert run("Limit[Sin[x]/x, x -> 0]", "mathematica") == 1
    assert run('Limit[1/x, x -> 0, Direction -> "FromBelow"]', "mathematica") is -oo
    assert run("Normal[Series[Exp[x], {x, 0, 3}]] + 1", "mathematica") == 2 + x + x**2 / 2 + x**3 / 6
    assert run("SeriesCoefficient[Tan[x], {x, 0, 7}]", "mathematica") == rational(17, 315)
    assert str(run("N[Pi, 20]", "mathematica")).startswith("3.14159265358979323")
    with pytest.raises(UnsupportedDomainError):
        run("series[x -> 0](sin(x)) + 1")


def test_run_passes_polynomial_options():
    assert run("Expand[(x + 1)^5, Modulus -> 2]", "mathematica") == ws.expand((x + 1)**5, modulus=2)
    assert run("expand((x + 1)^5) @ need(modulus(2))") == x**5 + x**4 + x + 1
    assert run("Factor[x^2 + 1, Modulus -> 2]", "mathematica") == (x + 1)**2
    assert run("Cancel[(x^2 - 1)/(x + 1), Modulus -> 3]", "mathematica") == x + 2
    assert run("Together[1/x + 1/(x + 1), Modulus -> 3]", "mathematica") == ws.together(1 / x + 1 / (x + 1), modulus=3)
    gaussian = (x - ws.I) * (x + ws.I)
    assert run("Factor[x^2 + 1, GaussianIntegers -> True]", "mathematica") == gaussian
    assert run("Factor[x^2 + 1, Extension -> I]", "mathematica") == gaussian
    assert run("factor(x^2 + 1) @ need(gaussian)") == gaussian
    assert run("Expand[(x + 1)^2, Modulus -> 0]", "mathematica") == x**2 + 2 * x + 1
    with pytest.raises(UnsupportedDomainError):
        run("Expand[(x + 1)^2, Modulus -> 4]", "mathematica")
    with pytest.raises(WolfSymbError):
        run("Expand[(x + 1)^2, Trig -> True]", "mathematica")
    with pytest.raises(WolfSymbError):
        run("expand(x) @ need(order(3))")


def test_mixed_prefactors_and_essential_singularities():
    x, a = ws.symbols("x alpha")
    s = ws.series(ws.exp(1 / x) + x**a + ws.sin(x), x, 0, 3)
    assert isinstance(s, ws.SeriesSum) and len(s) == 3
    assert ws.expand(s.truncate() - (ws.exp(1 / x) + x**a + x - x**3 / 6)) == 0
    e = ws.series(ws.exp(ws.exp(1 / x)) * (1 + x), x, 0, 2)
    assert e.prefactor == ws.exp(ws.exp(1 / x))
    assert ws.limit(ws.exp(1 / x) - x**-50, x, 0, direction="+") is ws.oo
    assert ws.limit(ws.exp(x) - x**100, x, ws.oo) is ws.oo
    assert str(ws.limit(x**3 - ws.exp(2 * x) * x, x, ws.oo)) == "-oo"


def test_inverse_series():
    x, y, a = ws.symbols("x y a")
    s = ws.inverse_series(ws.series(ws.sin(x), x, 0, 7))
    assert ws.expand(s.truncate() - ws.series(ws.asin(x), x, 0, 7).truncate()) == 0
    l = ws.inverse_series(ws.series(ws.exp(x), x, 0, 4), y)
    assert ws.expand(l.truncate() - ws.series(ws.log(y), y, 1, 4).truncate()) == 0
    sym = ws.inverse_series(ws.series(x + a * x**2, x, 0, 4))
    assert sym.coefficient(4) == -5 * a**3
    w = ws.inverse_series(ws.series(x * ws.exp(x), x, 0, 30))  # Lambert W: (-n)^(n-1)/n!
    assert w.coefficient(5) == ws.rational(625, 120) and w.coefficient(6) == ws.rational(-7776, 720)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.inverse_series(ws.series(x**2, x, 0, 4))


def test_branch_cut_side_audit_a1():
    x = ws.symbol("x")
    I = ws.I
    assert ws.series(ws.log(-1 - I * x), x, 0, 0).truncate() == -I * ws.pi
    assert ws.series(ws.sqrt(-1 - I * x), x, 0, 0).truncate() == -I
    assert ws.limit(ws.log(I * x - 1), x, 0, "-") == -I * ws.pi
    assert ws.limit(ws.log(I * x - 1), x, 0, "+") == I * ws.pi
    assert repr(ws.limit(ws.log(I * x - 1), x, 0)) == "Indeterminate"
    g = ws.symbol("g")
    with pytest.raises(ws.errors.UnsupportedDomainError):  # the side depends on Im(g)
        ws.series(ws.log(-1 - I * g * x), x, 0, 1)


def test_radicals_of_parameters_inside_calls_stay_in_the_rational_ring():
    # a^(7/2) inside exp(...) is lifted (a = u^2) instead of falling back to expression coefficients:
    # coefficients are canonical ((a^(1/2))^2 = a) and the series is fast
    import time
    x, a, b = ws.symbols("x a b")
    r = ws.rational
    s = ws.series(ws.exp(x * a ** r(1, 2)) * ws.exp(x * a ** r(1, 2)), x, 0, 2)
    assert s.coefficient(2) == 2 * a
    s = ws.series(ws.exp(x * a ** r(7, 2) / (1 - x * b ** r(1, 3))), x, 0, 3)
    assert s.coefficient(2) == a ** 7 / 2 + a ** r(7, 2) * b ** r(1, 3)
    e = ws.exp(sum((a ** r(7, 2) * x) ** k / (1 - b ** r(5, 2) * x ** k) for k in range(1, 6)))
    t = time.perf_counter()
    s = ws.series(e, x, 0, 6)
    assert time.perf_counter() - t < 2
    sub = {a: r(4, 9), b: r(9, 4)}                      # perfect squares: an exact rational check
    direct = ws.series(ws.substitute(e, sub), x, 0, 6)
    assert all(ws.together(ws.substitute(s.coefficient(k), sub) - direct.coefficient(k)) == 0 for k in range(7))


def test_series_times_expanded_laurent_polynomial():
    """Series * an expanded Laurent polynomial in the variable reads its coefficients and keeps only the terms the
    product needs (a kernel Series[...] * Expand[mm^k (c r - 8/3)^j] has powers far past the order); the result is
    that of the general expansion, also for factors that are not monomials in the variable."""
    from wolfsymb import api
    eh = api.symbol("eh")
    s = api.series(api.parse("1/(1-eh) + 3/eh"), eh, api.number(0), 4)
    for e, order in [("eh^(-3)*a + 2 + b*eh^2 + eh^9", 1), ("x", 4), ("7", 4), ("(1+eh)^3", 4),
                     ("sin(eh)*eh^2 + 1", 4), ("a*eh^2 + b*eh^5*c", 6), ("256*x^4/eh^8", -4), ("-3*eh^2", 6)]:
        direct = api.series(api.parse(f"(1/(1-eh) + 3/eh)*({e})"), eh, api.number(0), order)
        assert str(s * api.parse(e)) == str(direct), e
    big = api.expand(api.parse("(4*x/eh^2 + 2/eh + T*eh)^30"))
    t = api.series(api.parse("1 + eh + eh^2"), eh, api.number(0), 3)
    assert str(t * big) == str(api.series(api.parse("(1 + eh + eh^2)") * big, eh, api.number(0), -57))
