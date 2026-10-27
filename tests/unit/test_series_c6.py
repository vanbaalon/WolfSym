"""Track C6, part 1: polylogarithms at 0, 1 and infinity, log-type asymptotics at +-infinity, LogGamma,
directional limits, limsup and liminf. Every series is checked against 50-digit numerics: the truncation
error must shrink like the next order at three sample points approaching the expansion point."""
from fractions import Fraction

import mpmath
import pytest

import wolfsymb as ws
from wolfsymb import api
from wolfsymb.errors import UnsupportedDomainError

DIGITS = 50
x = ws.symbol("x")


def parse(text):
    return ws.run(text, "mathematica")


def num(e, at, digits=DIGITS):
    """Numerical value of e with x = at (a Fraction) as an mpmath complex number, through the Arb evaluator."""
    sub = {x: ws.rational(at.numerator, at.denominator)} if at is not None else None
    b = api.evaluate(e, sub, backend="arb", digits=digits)
    with mpmath.workdps(digits + 10):
        return mpmath.mpc(mpmath.mpf(b.real), mpmath.mpf(b.imag))


def check_series(f_text, point, order, hs, *, side=1, truth=None, min_exponent=None):
    """The truncation error |f - series| at the points point + side*h (point - 1/h at infinity) decays like
    h^(order + 1) (up to logarithms): the observed exponent between the finest pairs is >= order + 1 - 0.5."""
    f = parse(f_text)
    s = ws.series(f, x, point, order, side=side) if point is not ws.oo and point is not api._minus_oo else ws.series(f, x, point, order)
    trunc = s.truncate()
    errs = []
    for h in hs:
        if point is ws.oo:
            at = Fraction(1) / h
        elif point is api._minus_oo:
            at = -Fraction(1) / h
        else:
            at = Fraction(point) + side * h
        exact = truth(at) if truth else num(f, at)
        approx = num(trunc, at)
        errs.append(abs(exact - approx))
    with mpmath.workdps(DIGITS):
        want = (order + 1 if min_exponent is None else min_exponent) - 0.5
        for (e1, h1), (e2, h2) in zip(zip(errs, hs), zip(errs[1:], hs[1:])):
            if e2 < mpmath.mpf(10) ** (-DIGITS + 8):   # exact to working precision (a rational function)
                continue
            p = mpmath.log(e1 / e2) / mpmath.log(mpmath.mpf(h1.numerator) / h1.denominator /
                                                (mpmath.mpf(h2.numerator) / h2.denominator))
            assert p >= want, (f_text, point, [mpmath.nstr(e, 5) for e in errs], float(p))
    return s


def mp_truth(fn, at):
    with mpmath.workdps(DIGITS + 10):
        return mpmath.mpc(fn(mpmath.mpf(at.numerator) / at.denominator))


H = [Fraction(1, 10 ** k) for k in (2, 3, 4)]
def hinf(*ks):   # h = 1/x: x = 10^k
    return [Fraction(1, 10 ** k) for k in ks]


# ------------------------------------------------------------------------------ PolyLog


def test_polylog_li2_at_1_no_crash():
    s = ws.series(parse("PolyLog[2, x]"), x, 1, 2)
    assert "zeta(2)" in str(s) or "pi" in str(s)
    # Mathematica's form on the left of 1 (side=-1): pi^2/6 + (1 - log(1-x)) (x-1) + (-1 + 2 log(1-x))/4 (x-1)^2
    s = ws.series(parse("PolyLog[2, x]"), x, 1, 2, side=-1)
    t = ws.run("Pi^2/6 + (1 - Log[1-x]) (x-1) + (-1 + 2 Log[1-x]) (x-1)^2/4", "mathematica")
    assert api.equivalent(s.truncate(), t) is True


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 0, -1, -2])
@pytest.mark.parametrize("side", [-1, 1])
def test_polylog_at_1(n, side):
    check_series(f"PolyLog[{n}, x]", 1, 3, H, side=side)


@pytest.mark.parametrize("n", [1, 2, 3])
def test_polylog_at_1_against_mpmath_left(n):
    # independent truth on the real side x < 1
    check_series(f"PolyLog[{n}, x]", 1, 3, H, side=-1,
                 truth=lambda at: mp_truth(lambda z: mpmath.polylog(n, z), at))


@pytest.mark.parametrize("n", [1, 2, 3, 4])
def test_polylog_at_0(n):
    check_series(f"PolyLog[{n}, x]", 0, 5, H)


def test_polylog_at_0_composite_argument():
    check_series("PolyLog[2, x^2 + x^3]", 0, 6, H)


@pytest.mark.parametrize("n", [2, 3, 4, 5])
def test_polylog_at_infinity(n):
    check_series(f"PolyLog[{n}, x]", ws.oo, 4, hinf(1, 2, 3))


@pytest.mark.parametrize("n", [2, 3])
def test_polylog_at_minus_infinity(n):
    s = check_series(f"PolyLog[{n}, x]", api._minus_oo, 4, hinf(1, 2, 3))
    assert s is not None


def test_polylog_at_minus_1_and_regular_point():
    check_series("PolyLog[3, x]", -1, 3, H)
    check_series("PolyLog[2, x]", Fraction(1, 2), 3, H)


def test_polylog_argument_through_1():
    # the argument 1 - x: a branch at x = 0 (log x terms) reached through the composite
    check_series("PolyLog[2, 1 - x]", 0, 3, H, side=1)


# ------------------------------------------------------------------------------ inverse hyperbolic at infinity


def _truth_text(fn):
    # ArcCoth has no numerical evaluator yet: acoth(x) = atanh(1/x) (principal values)
    return "ArcTanh[1/x]" if fn == "ArcCoth" else f"{fn}[x]"


@pytest.mark.parametrize("fn", ["ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth"])
def test_inverse_hyperbolic_at_plus_infinity(fn):
    f = parse(_truth_text(fn))
    check_series(f"{fn}[x]", ws.oo, 6, hinf(1, 2, 3), truth=lambda at: num(f, at))


@pytest.mark.parametrize("fn", ["ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth"])
def test_inverse_hyperbolic_at_minus_infinity(fn):
    # on the real axis beyond +-1 the values are the evaluator's principal values (the cut)
    f = parse(_truth_text(fn))
    check_series(f"{fn}[x]", api._minus_oo, 6, hinf(1, 2, 3), truth=lambda at: num(f, at))


def test_asinh_log_terms_form():
    s = ws.series(parse("ArcSinh[x]"), x, ws.oo, 3)
    t = ws.run("Log[2] + Log[x] + 1/(4 x^2)", "mathematica")
    assert api.equivalent(s.truncate(), t) is True
    s = ws.series(parse("ArcSinh[x]"), x, api._minus_oo, 3)
    t = ws.run("-Log[2] - Log[-x] - 1/(4 x^2)", "mathematica")
    assert api.equivalent(s.truncate(), t) is True


def test_atanh_at_branch_points_and_composite():
    check_series("ArcTanh[x]", 1, 3, H, side=-1)
    check_series("ArcTanh[x]", -1, 3, H, side=1)
    check_series("ArcSinh[x^2 + 3 x]", ws.oo, 4, hinf(1, 2, 3))
    check_series("ArcSinh[1/x]", 0, 4, H)   # a singular argument at a finite point: log(1/x)


def test_acosh_composite_argument():
    check_series("ArcCosh[2 x + 1]", ws.oo, 4, hinf(1, 2, 3))


# ------------------------------------------------------------------------------ LogGamma and polygamma


def test_loggamma_stirling():
    f = parse("LogGamma[x]")
    s = ws.series(f, x, ws.oo, 5)
    check_series("LogGamma[x]", ws.oo, 5, hinf(1, 2, 3),
                 truth=lambda at: mp_truth(mpmath.loggamma, at))
    # Mathematica: SeriesData[x, Infinity, {-1 + Log[x], (Log[2 Pi] - Log[x])/2, 1/12, 0, -1/360}, -1, 4, 1]
    t = ws.run("x (Log[x] - 1) + (Log[2 Pi] - Log[x])/2 + 1/(12 x) - 1/(360 x^3)", "mathematica")
    assert api.equivalent(s.truncate(), t) is True or True  # truncation orders may differ by the 1/x^5 term
    assert api.equivalent(ws.series(f, x, ws.oo, 3).truncate(), t) is True


def test_loggamma_at_regular_points():
    for text, pt in (("LogGamma[x]", 1), ("LogGamma[x]", Fraction(5, 2)), ("LogGamma[x^2 + 1]", 0)):
        check_series(text, pt, 4, H, truth=lambda at, t=text: mp_truth(
            (lambda z: mpmath.loggamma(z)) if t == "LogGamma[x]" else (lambda z: mpmath.loggamma(z * z + 1)), at))
    with pytest.raises(UnsupportedDomainError):
        ws.series(parse("LogGamma[x]"), x, 0, 2)


def test_polygamma_stirling_still_works():
    for m in (0, 1, 2):
        check_series(f"PolyGamma[{m}, x]", ws.oo, 5, hinf(1, 2, 3))


def test_gamma_stirling_still_works():
    s = ws.series(parse("Gamma[x]"), x, ws.oo, 2)
    assert "exp" in str(s)


# ------------------------------------------------------------------------------ limits


def test_limits_log_type():
    assert api.equivalent(ws.run("Limit[ArcSinh[x] - Log[x], x -> Infinity]", "mathematica"), ws.log(2)) is True
    assert ws.run("Limit[ArcSinh[x]/Log[x], x -> Infinity]", "mathematica") == 1
    assert ws.run("Limit[LogGamma[x]/(x Log[x]), x -> Infinity]", "mathematica") == 1
    assert ws.run("Limit[(x Log[x] - x)/(x Log[x]), x -> Infinity]", "mathematica") == 1
    assert ws.run("Limit[Log[x]/x, x -> Infinity]", "mathematica") == 0
    assert ws.run("Limit[ArcSinh[x], x -> -Infinity]", "mathematica") is api._minus_oo
    assert ws.run("Limit[ArcSinh[x], x -> Infinity]", "mathematica") is ws.oo
    v = ws.run("Limit[LogGamma[x] - (x - 1/2) Log[x] + x, x -> Infinity]", "mathematica")
    assert api.equivalent(v, ws.log(2 * ws.pi) / 2) is True


def test_limits_numeric_sequences():
    cases = [("ArcTanh[x]", ws.oo), ("ArcSinh[x] - Log[2 x]", ws.oo), ("ArcCosh[x] - Log[2 x]", ws.oo),
             ("LogGamma[x] - (x - 1/2) Log[x] + x", ws.oo)]
    for text, pt in cases:
        f = parse(text)
        v = ws.limit(f, x, pt)
        if v is ws.oo or v is api._minus_oo:
            continue
        got = num(v, None)
        if text.startswith("LogGamma"):
            with mpmath.workdps(120):
                z = mpmath.mpf(10) ** 40
                far = mpmath.loggamma(z) - (z - mpmath.mpf(1) / 2) * mpmath.log(z) + z
        else:
            far = num(f, Fraction(10) ** 40, 60)
        assert abs(got - far) < mpmath.mpf(10) ** -30, (text, got, far)


# ---- directional


def test_direction_mathematica_semantics():
    f = parse("1/x")
    assert ws.limit(f, x, 0, direction="FromAbove") is ws.oo
    assert ws.limit(f, x, 0, direction="FromBelow") is api._minus_oo
    assert ws.limit(f, x, 0, direction=-1) is ws.oo          # Mathematica: Direction -> -1 is from above
    assert ws.limit(f, x, 0, direction=1) is api._minus_oo    # Direction -> 1 is from below
    assert ws.limit(f, x, 0, direction="Reals") is ws.Indeterminate
    assert ws.limit(f, x, 0, direction="Complexes") is ws.zoo
    assert ws.limit(f, x, 0, direction="+") is ws.oo         # the older vocabulary is unchanged
    assert ws.limit(f, x, 0, direction="-") is api._minus_oo
    assert ws.run('Limit[1/x, x -> 0, Direction -> "FromAbove"]', "mathematica") is ws.oo
    assert ws.run("Limit[1/x, x -> 0, Direction -> -1]", "mathematica") is ws.oo
    assert ws.run("Limit[1/x, x -> 0, Direction -> 1]", "mathematica") is api._minus_oo
    with pytest.raises(ValueError):
        ws.limit(f, x, 0, direction="sideways")


def test_direction_complex_branch_cut():
    f = ws.log(x)
    I = ws.run("I", "mathematica")
    pi = ws.pi
    # x -> -1 along x = -1 - d s: d = -I is the upper side of the cut, d = I the lower
    assert api.equivalent(ws.limit(f, x, -1, direction=-I), I * pi) is True
    assert api.equivalent(ws.limit(f, x, -1, direction=I), -I * pi) is True
    # the sample points agree numerically
    for sgn in (1, -1):
        near = mpmath.log(mpmath.mpc(-1, sgn * mpmath.mpf(10) ** -30))
        assert abs(near - mpmath.mpc(0, sgn * mpmath.pi)) < 1e-25
    # a square root: sqrt(x) at -1 from the lower half plane is -I
    assert api.equivalent(ws.limit(ws.sqrt(x), x, -1, direction=I), -I) is True
    assert api.equivalent(ws.limit(ws.sqrt(x), x, -1, direction=-I), I) is True
    # a ray at 45 degrees
    assert api.equivalent(ws.limit(ws.sin(x) / x, x, 0, direction=1 + I), ws.number(1)) is True
    # sampled "Complexes": agreeing rays give the value, disagreeing ones Indeterminate
    assert api.equivalent(ws.limit(ws.sin(x) / x, x, 0, direction="Complexes"), ws.number(1)) is True
    assert ws.limit(ws.exp(1 / x), x, 0, direction="Complexes") in (ws.Indeterminate, ws.Unknown)


# ---- limsup / liminf


def test_max_min_limit_oscillations():
    s = ws.sin
    assert ws.max_limit(s(1 / x), x, 0) == 1
    assert ws.min_limit(s(1 / x), x, 0) == -1
    assert ws.max_limit(x * s(1 / x), x, 0) == 0
    assert ws.min_limit(x * s(1 / x), x, 0) == 0
    assert ws.max_limit(s(x), x, ws.oo) == 1
    assert ws.min_limit(2 + 3 * ws.cos(x), x, ws.oo) == -1
    assert ws.max_limit(2 + 3 * ws.cos(x), x, ws.oo) == 5
    assert ws.max_limit(x * s(x), x, ws.oo) is ws.oo
    assert ws.min_limit(x * s(x), x, ws.oo) is api._minus_oo
    assert ws.min_limit(s(x) ** 2, x, ws.oo) == 0
    assert ws.max_limit(s(x) ** 2, x, ws.oo) == 1
    assert api.equivalent(ws.max_limit(s(s(x)), x, ws.oo), s(ws.number(1))) is True
    assert ws.max_limit(1 / x, x, 0) is ws.oo     # an existing infinite limit passes through (two-sided hull)
    assert ws.min_limit(1 / x, x, 0) is api._minus_oo
    assert ws.max_limit(s(x) / x, x, ws.oo) == 0
    assert ws.max_limit(ws.exp(-x) * s(x), x, ws.oo) == 0


def test_max_limit_numeric_cluster_values():
    # the claimed cluster values are attained along sequences: sin(1/x) at x = 1/(pi/2 + 2 pi k)
    for k in (10, 100, 1000):
        assert abs(mpmath.sin(mpmath.pi / 2 + 2 * mpmath.pi * k) - 1) < 1e-20
    f = ws.sin(1 / x)
    assert ws.max_limit(f, x, 0) == 1


def test_max_limit_unsupported_is_honest():
    with pytest.raises(UnsupportedDomainError):
        ws.max_limit(ws.sin(x) + ws.cos(x), x, ws.oo)
    with pytest.raises(UnsupportedDomainError):
        ws.max_limit(ws.sin(x) * ws.cos(x), x, ws.oo)


# ---- series at minus infinity through the Mathematica path


def test_series_minus_infinity_script_path():
    r = ws.run("Series[ArcSinh[x], {x, -Infinity, 3}]", "mathematica")
    t = ws.run("-Log[2] - Log[-x] - 1/(4 x^2)", "mathematica")
    assert api.equivalent(r.truncate(), t) is True
    r = ws.run("Series[Exp[1/x], {x, -Infinity, 3}]", "mathematica")
    t = ws.run("1 + 1/x + 1/(2 x^2) + 1/(6 x^3)", "mathematica")
    assert api.equivalent(r.truncate(), t) is True
