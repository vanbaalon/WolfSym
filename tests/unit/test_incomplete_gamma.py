"""The upper incomplete gamma function Gamma(a, z) = gamma(a, z), the generalized gamma(a, z0, z1) and the
regularized gammaRegularized(a, z) (Mathematica Gamma[a, z], Gamma[a, z0, z1], GammaRegularized[a, z]; W10-17).

Numerics (Arb, certified) are compared at 30 digits with mpmath.gammainc, an independent evaluator, at 240 random
points with negative and complex a and z near (and on) the cut (-inf, 0]; identities by the zero test; round trips
through the text form and the Mathematica form."""

import random
from fractions import Fraction

import mpmath
import pytest

import wolfsymb as w
from wolfsymb import calculus
from wolfsymb.convert import convert_text

a, z, z0, z1 = w.symbols("a z z0 z1")
x = w.symbol("x", real=True)


def _q(f: Fraction) -> str:
    return f"({f.numerator}/{f.denominator})" if f.denominator != 1 else str(f.numerator)


def _cx(re: Fraction, im: Fraction) -> str:
    return f"({_q(re)} + {_q(im)}*I)" if im else _q(re)


def _mp(f: Fraction):
    return mpmath.mpf(f.numerator) / f.denominator


def _points(n, seed):
    rnd = random.Random(seed)
    pts = []
    while len(pts) < n:
        k = len(pts)
        ar = Fraction(rnd.randint(-60, 60), rnd.choice([2, 3, 5, 7, 11]))
        if ar <= 0 and ar.denominator == 1:
            continue                                              # a pole of Gamma(a)
        ai = Fraction(rnd.randint(-30, 30), 10) if k % 3 == 0 else Fraction(0)
        zr = Fraction(rnd.randint(-80, 80), rnd.choice([4, 7, 10]))
        zi = Fraction(rnd.randint(-80, 80), rnd.choice([4, 7, 10]))
        if k % 4 == 1:                                            # just off the cut, both sides
            zr, zi = -abs(zr) - Fraction(1, 50), Fraction(rnd.choice([-1, 1]), 10 ** 9)
        elif k % 4 == 2:                                          # on the cut: the limit from above
            zr, zi = -abs(zr) - Fraction(1, 50), Fraction(0)
        if zr == 0 and zi == 0:
            continue
        pts.append((ar, ai, zr, zi))
    return pts


def _ball(e, digits=30):
    b = w.evaluate(e, backend="arb", digits=digits)
    return mpmath.mpc(mpmath.mpf(b.real), mpmath.mpf(b.imag) if b.imag else 0)


@pytest.mark.parametrize("regularized", [False, True])
def test_arb_vs_mpmath_gammainc_240_points(regularized):
    head = "gammaRegularized" if regularized else "gamma"
    done = 0
    with mpmath.workdps(60):
        for ar, ai, zr, zi in _points(240, 17 if regularized else 5):
            e = w.parse(f"{head}({_cx(ar, ai)}, {_cx(zr, zi)})")
            aa = mpmath.mpc(_mp(ar), _mp(ai))
            zz = mpmath.mpc(_mp(zr), _mp(zi))
            if zi == 0 and zr < 0:                                # Mathematica's value on the cut: from above
                zz = mpmath.mpc(_mp(zr), mpmath.mpf(10) ** -45)
            ref = mpmath.gammainc(aa, zz, regularized=regularized)
            got = _ball(e)
            assert abs(got - ref) <= mpmath.mpf(10) ** -27 * max(1, abs(ref)), (str(e), got, ref)
            done += 1
    assert done == 240


def test_real_values_are_real():
    b = w.evaluate(w.parse("gamma(1/3, 2)"), backend="arb", digits=30)
    assert not b.imag or float(b.imag) == 0
    assert str(b.real).startswith("0.0681364144414591361659959249")


def test_auto_evaluation_matches_mathematica():
    # Mathematica 15: Gamma[1, z] = GammaRegularized[1, z] = E^-z; GammaRegularized[0, z] = GammaRegularized[-n, z] = 0;
    # Gamma[3, z], Gamma[5/2, z], GammaRegularized[3, z], Gamma[1/2, z], Gamma[0, z], Gamma[-1, z] stay unevaluated
    assert w.parse("gamma(1, z)") == w.exp(-z) == w.parse("gammaRegularized(1, z)")
    assert w.parse("gammaRegularized(0, z)") == 0 and w.parse("gammaRegularized(-2, z)") == 0
    assert w.parse("gammaRegularized(0, 0)") == 0
    for s in ("gamma(2, z)", "gamma(3, z)", "gamma(5/2, z)", "gamma(1/2, z)", "gamma(-1, z)", "gammaRegularized(3, z)",
              "gammaRegularized(1/2, z)", "gammaRegularized(-1/2, z)", "gammaRegularized(-1, 0)"):
        e = w.parse(s)
        assert e.kind == "call" and len(e.args) == 2, s
    # z = 0 (numeric Re a > 0): Gamma[1, 0] = 1, Gamma[3, 0] = 2, Gamma[1/2, 0] = Gamma(1/2) = Sqrt[Pi], GammaRegularized[3, 0] = 1
    assert w.parse("gamma(1, 0)") == 1 and w.parse("gamma(3, 0)") == 2 and w.parse("gammaRegularized(3, 0)") == 1
    assert w.parse("gamma(1/2, 0)") == w.parse("gamma(1/2)") and w.parse("gammaRegularized(5/2, 0)") == 1
    assert w.parse("gamma(1 + I, 0)") == w.parse("gamma(1 + I)")
    # Gamma[a, 0] for Re a <= 0 is ComplexInfinity / Infinity / Indeterminate in Mathematica: no such value here
    for s in ("gamma(-1, 0)", "gamma(0, 0)", "gamma(-1/2, 0)", "gamma(I, 0)", "gamma(-1 + I, 0)"):
        e = w.parse(s)
        assert e.kind == "call" and e.name == "Gamma" and len(e.args) == 2, s


def test_function_expand_gives_the_closed_forms():
    assert w.function_expand(w.parse("gamma(1/2, z)")) == w.sqrt(w.pi) * w.erfc(w.sqrt(z))
    assert w.function_expand(w.parse("gammaRegularized(1/2, z)")) == w.erfc(w.sqrt(z))
    assert w.function_expand(w.parse("gamma(3, z)")) == w.exp(-z) * (z ** 2 + 2 * z + 2)
    assert w.function_expand(w.parse("gammaRegularized(3, z)")) == w.exp(-z) * (z ** 2 + 2 * z + 2) / 2
    assert w.function_expand(w.parse("gamma(0, z)")) == w.expIntegralE(1, z)
    assert w.function_expand(w.parse("gamma(-1, z)")) == w.parse("gamma(-1, z)")
    # the closed forms agree with the function: checked at 30 digits against mpmath at exact rational/complex points
    with mpmath.workdps(40):
        R = mpmath.mpf
        for s, aa, zz, reg in (("gamma(7/2, 3/2 + I)", R(7) / 2, mpmath.mpc(R(3) / 2, 1), False),
                               ("gamma(5/2, 3/2 + I)", R(5) / 2, mpmath.mpc(R(3) / 2, 1), False),
                               ("gammaRegularized(7/2, -1/3 + I)", R(7) / 2, mpmath.mpc(-R(1) / 3, 1), True),
                               ("gamma(6, -2 + I/3)", R(6), mpmath.mpc(-2, R(1) / 3), False),
                               ("gammaRegularized(5, 1/3)", R(5), R(1) / 3, True),
                               ("gamma(0, 2/3)", R(0), R(2) / 3, False)):
            assert abs(_ball(w.function_expand(w.parse(s))) - mpmath.gammainc(aa, zz, regularized=reg)) < 1e-25, s
            assert abs(_ball(w.parse(s)) - mpmath.gammainc(aa, zz, regularized=reg)) < 1e-25, s


def test_a_zero_simplify_needs_positive_real_part():
    assert w.simplify(w.parse("gamma(a, 0) - gamma(a)"), assumptions="a > 0") == 0
    assert w.full_simplify(w.parse("gamma(x, 0) - gamma(x)"), assumptions="x > 0") == 0
    assert w.simplify(w.parse("gammaRegularized(a, 0)"), assumptions="a > 0") == 1
    assert w.simplify(w.parse("gamma(a, 0) - gamma(a)")) != 0           # no side condition, no rewrite


def test_recurrence_identities_by_zero_test():
    assert calculus.is_zero(w.parse("gamma(a + 1, z) - a*gamma(a, z) - z^a*exp(-z)"))
    assert calculus.is_zero(w.parse("gamma(5/2, z) - (3/2)*gamma(3/2, z) - z^(3/2)*exp(-z)"))
    assert calculus.is_zero(w.parse("gamma(a, z0, z1) - gamma(a, z0) + gamma(a, z1)"))
    assert w.simplify(w.parse("gamma(a + 1, z) - a*gamma(a, z)")) == w.parse("z^a*exp(-z)")


def test_derivatives():
    assert calculus.is_zero(w.diff(w.parse("gamma(a, z)"), z) + z ** (a - 1) * w.exp(-z))
    assert calculus.is_zero(w.diff(w.parse("gammaRegularized(a, z)"), z) + z ** (a - 1) * w.exp(-z) / w.gamma(a))
    d2 = w.diff(w.parse("gamma(a, z)"), z, 2)
    assert calculus.is_zero(d2 - (z ** (a - 1) * w.exp(-z) - (a - 1) * z ** (a - 2) * w.exp(-z)))
    da = w.diff(w.parse("gamma(a, z)"), a)                              # d/da stays a derivative head
    assert da.kind == "call" and da.head.orders
    # numerical check of d/dz against mpmath's differentiation of gammainc
    with mpmath.workdps(40):
        for av, zv in (("1/3", "2"), ("-5/7", "3/2"), ("9/4", "1/10")):
            e = w.diff(w.parse(f"gamma({av}, z)"), z)
            got = _ball(w.substitute(e, {z: w.parse(zv)}))
            ref = mpmath.diff(lambda t: mpmath.gammainc(_mp(Fraction(av)), t), _mp(Fraction(zv)))
            assert abs(got - ref) < 1e-20


def test_series_and_limit():
    s = w.series(w.parse("gamma(a, z)"), z, w.oo, 3)                     # Gamma(a, z) ~ z^(a-1) e^-z (1 + (a-1)/z + ...)
    assert str(s).startswith("z^(a - 1) * exp(-z) * (1 + (a - 1) / z + (a^2 - 3 * a + 2) / z^2")
    assert w.limit(w.parse("gamma(1/3, z)"), z, w.oo) == 0
    assert w.limit(w.parse("gamma(-1/2, z)"), z, w.oo) == 0
    assert w.limit(w.parse("gamma(a, z)"), z, w.oo) == 0 and w.limit(w.parse("gammaRegularized(a, z)"), z, w.oo) == 0
    assert w.limit(w.parse("gamma(3, z)"), z, w.oo) == 0 and w.limit(w.parse("gamma(1/2, z)"), z, w.oo) == 0
    # exp(-polynomial) beats z^a for any constant a (also complex or symbolic): Mathematica Limit[z^a Exp[-z], z -> oo] = 0
    for s in ("z^a*exp(-z)", "z^(a - 1)*exp(-z)/gamma(a)", "(z^2 + 1)^a*exp(-z^2)", "z^(2 + I)*exp(-3*z)"):
        assert w.limit(w.parse(s), z, w.oo) == 0, s
    assert w.limit(w.parse("z^a*exp(z)"), z, w.oo) is not w.parse("0")   # not decided as 0 (the growing case)
    # the asymptotic series at z = 50 (a = 1/3): the omitted terms are O(z^-3)
    with mpmath.workdps(30):
        av, zv = mpmath.mpf(1) / 3, mpmath.mpf(50)
        asy = zv ** (av - 1) * mpmath.exp(-zv) * sum(mpmath.rf(1 - av, k) * (-1) ** k / zv ** k for k in range(3))
        assert abs(asy / mpmath.gammainc(av, zv) - 1) < 1e-4


def test_taylor_at_a_regular_point_matches_numerics():
    assert str(w.series(w.parse("gamma(3, z)"), z, 0, 4)).startswith("2 - z^3 / 3 + z^4 / 4")   # entire for integer a >= 1
    ser = w.series(w.parse("gamma(1/3, z)"), z, 1, 4)
    assert str(ser).startswith("Gamma(1/3, 1) - exp(-1) * (z - 1)")
    base, d1 = _ball(w.parse("gamma(1/3, 1)")), -mpmath.exp(-1)          # d/dz = -z^(a-1) e^-z = -e^-1 at z = 1
    d2 = mpmath.exp(-1) * (1 - mpmath.mpf(1) / 3 + 1) * 0 + mpmath.diff(lambda t: -t ** (mpmath.mpf(1) / 3 - 1) * mpmath.exp(-t), 1)
    h = mpmath.mpf(1) / 100
    assert abs(_ball(w.parse("gamma(1/3, 101/100)")) - (base + d1 * h + d2 * h ** 2 / 2)) < 1e-5


def test_series_at_zero_non_integer_order_is_refused():
    with pytest.raises(Exception):
        w.series(w.parse("gamma(1/3, z)"), z, 0, 3)


@pytest.mark.parametrize("s", ["gamma(a, z)", "gamma(1/3, 2 + I)", "gammaRegularized(a, z)", "gamma(a, z) - gamma(a)",
                               "gamma(a, 0)", "gamma(a, z, x)", "diff(gamma(a, z), a)", "gamma(0, z)"])
def test_text_and_mathematica_round_trips(s):
    e = w.parse(s)
    assert w.parse(str(e)) == e
    assert w.from_mathematica(w.to_mathematica(e)) == e


def test_mathematica_forms_and_converter():
    assert w.to_mathematica(w.parse("gamma(a, z)")) == "Gamma[a, z]"
    assert w.to_mathematica(w.parse("gammaRegularized(a, z)")) == "GammaRegularized[a, z]"
    assert w.from_mathematica("Gamma[a, z]") == w.parse("gamma(a, z)")
    assert w.from_mathematica("Gamma[a]") == w.parse("gamma(a)")
    assert w.from_mathematica("Gamma[a, z0, z1]") == w.parse("gamma(a, z0) - gamma(a, z1)") == w.gamma(a, z0, z1)
    assert w.from_mathematica("GammaRegularized[a, z]") == w.gammaRegularized(a, z)
    assert w.parse("Gamma(a, z)") == w.parse("gamma(a, z)") == w.gamma(a, z)
    text = convert_text("Gamma[x,0]-Gamma[x]")
    assert "gamma(x, 0) - gamma(x)" in (text if isinstance(text, str) else text.text)


def test_latex_and_catalogue():
    assert w.latex(w.parse("gamma(a, z)")) == r"\Gamma\left(a, z\right)"
    assert w.latex(w.parse("gamma(a)")) == r"\Gamma\left(a\right)"
    cat = w.function_catalogue()
    assert "gammaRegularized" in cat


def test_domain_reports_the_cut_not_the_gamma_poles():
    from wolfsymb.domain import domain_info
    kinds = domain_info(w.parse("gamma(a, z)")).kinds()
    assert "cut" in kinds and "pole" not in kinds
    assert "pole" in domain_info(w.parse("gamma(a)")).kinds()


def test_cut_values_follow_mathematica_from_above():
    b = w.evaluate(w.parse("gamma(1/3, -2)"), backend="arb", digits=30)
    assert str(b.real).startswith("-1.0878682300600388859523431115")
    assert str(b.imag).startswith("-6.524300698871954646472794")


def test_simplify_uses_the_closed_forms_only_when_smaller():
    # kept compact when alone (Mathematica: Simplify[Gamma[3, z]] stays); the closed forms cancel in differences
    for s in ("gamma(3, z)", "gamma(5/2, z)", "gammaRegularized(1/2, z)", "gamma(1/2, z)"):
        assert w.simplify(w.parse(s)) == w.parse(s) and w.full_simplify(w.parse(s)) == w.parse(s)
    for s in ("gamma(3, z) - exp(-z)*(z^2 + 2*z + 2)", "gamma(1/2, z) - sqrt(pi)*erfc(sqrt(z))",
              "gammaRegularized(3, z) - exp(-z)*(z^2 + 2*z + 2)/2", "gamma(0, z) - expIntegralE(1, z)"):
        assert w.simplify(w.parse(s)) == 0 and w.full_simplify(w.parse(s)) == 0, s


def test_two_argument_gamma_is_not_the_complete_gamma_in_special_values():
    # Gamma(1/2, z) once simplified to sqrt(pi) (the half-integer rule of Gamma(a) matched Gamma(a, z))
    assert w.simplify(w.parse("gamma(1/2, z) - x")) == w.parse("gamma(1/2, z) - x")
    assert w.simplify(w.parse("gamma(3/2, z)*x")) == w.parse("gamma(3/2, z)*x")
    assert w.simplify(w.parse("gamma(1/2, z)*gamma(1/2, z)")) == w.parse("gamma(1/2, z)^2")
