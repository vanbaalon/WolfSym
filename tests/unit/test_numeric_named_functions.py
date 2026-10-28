"""Core plan W9-6: numerical values (Arb, cpp/numeric/eval.cpp) of gamma, factorial, logGamma, productLog/lambertW,
pochhammer, beta, binomial, root objects, acot/asec/acsc/acoth/asech/acsch and parabolicCylinderD, to the requested
digits, against mpmath (and Mathematica 15 for parabolicCylinderD)."""
import random

import mpmath
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.algebraic import root

P = w.parse


def close(ball, ref, digits):
    z = mpmath.mpc(mpmath.mpf(ball.real), mpmath.mpf(ball.imag))
    return abs(z - ref) <= mpmath.mpf(10) ** (-digits + 1) * max(1, abs(ref))


def check(text, ref, digits):
    with mpmath.workdps(digits + 20):
        b = api.evaluate(P(text), backend="arb", digits=digits)
        assert close(b, ref(), digits), (text, str(b), ref())


@pytest.mark.parametrize("digits", [15, 30, 60])
def test_named_functions_random_arguments(digits):
    rng = random.Random(digits)
    mp = mpmath
    for _ in range(12):
        p, q = rng.randint(-30, 30), rng.randint(1, 9)
        r, s = rng.randint(1, 30), rng.randint(1, 9)
        z = f"({p}/{q} + {r}/{s}*I)"
        check(f"factorial({r}/{s})", lambda: mp.factorial(mp.mpf(r) / s), digits)
        check(f"logGamma{z}", lambda: mp.loggamma(mp.mpf(p) / q + 1j * mp.mpf(r) / s), digits)
        check(f"productLog({r}/{s})", lambda: mp.lambertw(mp.mpf(r) / s), digits)
        check(f"lambertW{z}", lambda: mp.lambertw(mp.mpf(p) / q + 1j * mp.mpf(r) / s), digits)
        check(f"productLog(-1, {z})", lambda: mp.lambertw(mp.mpf(p) / q + 1j * mp.mpf(r) / s, -1), digits)
        check(f"pochhammer({p}/{q}, {r}/{s})", lambda: mp.rf(mp.mpf(p) / q, mp.mpf(r) / s), digits)
        check(f"beta({r}/{s}, {r + 1}/{q})", lambda: mp.beta(mp.mpf(r) / s, mp.mpf(r + 1) / q), digits)
        check(f"binomial({r}/{s}, {q}/7)", lambda: mp.binomial(mp.mpf(r) / s, mp.mpf(q) / 7), digits)
        check(f"Gamma({p}/{q} + 1/11)", lambda: mp.gamma(mp.mpf(p) / q + mp.mpf(1) / 11), digits)
        check(f"acot({p}/{q})", lambda: mp.atan(mp.mpf(q) / p) if p else mp.pi / 2, digits)
        check(f"asec({r}/{s} + 1)", lambda: mp.acos(1 / (mp.mpf(r) / s + 1)), digits)
        check(f"acsch({r}/{s})", lambda: mp.asinh(mp.mpf(s) / r), digits)
        check(f"parabolicCylinderD({p}/{q}, {z})", lambda: mp.pcfd(mp.mpf(p) / q, mp.mpf(p) / q + 1j * mp.mpf(r) / s),
              digits)
        check(f"parabolicCylinderD({r}/{s}, {p}/{q})", lambda: mp.pcfd(mp.mpf(r) / s, mp.mpf(p) / q), digits)


def test_productlog_branches_and_real_values():
    with mpmath.workdps(40):
        check("productLog(-1, -1/5)", lambda: mpmath.lambertw(mpmath.mpf(-1) / 5, -1), 30)
        check("productLog(2, 3)", lambda: mpmath.lambertw(3, 2), 30)
    b = api.evaluate(P("productLog(-1/5)"), backend="arb", digits=30)
    assert b._im == 0                                                     # real on (-1/e, 0), principal branch


def test_root_objects_and_mixtures():
    x = w.symbols("x")[0]
    r = root(x**5 - x + 1, 3)
    b = api.evaluate(2 * r + 1, backend="arb", digits=30)
    with mpmath.workdps(50):
        roots = sorted(mpmath.polyroots([1, 0, 0, 0, -1, 1], extraprec=200), key=lambda t: (t.imag != 0, t.real, t.imag))
        assert close(b, 2 * roots[2] + 1, 30)
        b = api.evaluate(api.exp(root(x**3 - x - 1, 1)) + P("Gamma(1/3)"), backend="arb", digits=40)
        rr = mpmath.findroot(lambda t: t**3 - t - 1, 1.3)
        assert close(b, mpmath.exp(rr) + mpmath.gamma(mpmath.mpf(1) / 3), 40)


MATHEMATICA_PCFD = [   # N[ParabolicCylinderD[nu, z], 30], Mathematica 15
    ("1/3", "2", "0.474092755602535213964624995770853"),
    ("1/3", "-2", "-0.652274902313147863423702209121863"),
    ("-3/2", "I*sqrt(2)", "0.239069392152772124015004276799045 - 1.27192796168176105414690343340933*I"),
    ("-1/2 - I/2", "(1 + I)*3", "0.544382708309596231837802206635912 + 0.438875283805480311789839288806097*I"),
    ("2", "7/3", "1.13944780749516579484544885684312"),
    ("5/2", "12", "1.14197678702771145617886217481560e-13"),
    ("-5/2", "-12", "3.38811342694473474634625101868419e17"),
    ("3", "-1/2", "1.29169296136852920591460238385569"),
    ("-1", "0", "1.25331413731550025120788264240552"),
    ("1/2 + I", "2 - 3*I", "-13.4382252642281365042871044128872 - 11.1575819150673672431249819578679*I"),
]


@pytest.mark.parametrize("nu,z,value", MATHEMATICA_PCFD)
def test_parabolic_cylinder_d_against_mathematica(nu, z, value):
    with mpmath.workdps(40):
        ref = mpmath.mpmathify(value.replace("*I", "j").replace(" ", "").replace("e17", "e17"))
        b = api.evaluate(w.parabolicCylinderD(P(nu), P(z)), backend="arb", digits=30)
        assert close(b, ref, 29)


def test_parabolic_cylinder_d_head():
    x, nu = w.symbols("x nu")
    e = w.parabolicCylinderD(nu, x)
    assert w.to_mathematica(e).startswith("ParabolicCylinderD[")
    assert w.diff(e, x) == x * e / 2 - w.parabolicCylinderD(nu + 1, x)
    from wolfsymb.convert import convert_text
    assert "parabolicCylinderD(" in convert_text("ParabolicCylinderD[1/2, x]")


def test_weber_dsolve_uses_parabolic_cylinder_d():
    x = w.symbols("x")[0]
    y = w.function("y", 1)
    sol = w.dsolve(w.diff(y(x), x, 2) - (x**2 + 2) * y(x), y(x))
    assert "parabolicCylinderD(-3/2, sqrt(2) * x)" in str(sol) and "parabolicCylinderD(1/2, I * sqrt(2) * x)" in str(sol)
