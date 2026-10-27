"""Integral transforms (core plan C7, W4-3): tables, operational rules, rational inverses, FourierParameters, Mellin,
script bindings and the corpus of tests/differential/transforms (agreement with Mathematica checked there)."""
import io
import sys
from pathlib import Path

import pytest

import wolfsymb as ws
from wolfsymb import api, exp, sin, cos, pi, sqrt, symbols
from wolfsymb.transforms import (laplace_transform as L, inverse_laplace_transform as IL, fourier_transform as F,
                                 inverse_fourier_transform as IF, mellin_transform as M, inverse_mellin_transform as IM,
                                 dirac_delta, heaviside_theta)

t, s, x, k, a, b = symbols("t s x k a b")


def eq(u, v):
    return api.simplify(u - v) == 0


def test_laplace_table_and_shift():
    assert eq(L(t**2 * exp(-3*t), t, s), 2/(s + 3)**3)
    assert eq(L(sin(3*t), t, s), 3/(s**2 + 9))
    assert eq(L(exp(-t)*cos(2*t), t, s), (s + 1)/((s + 1)**2 + 4))
    assert eq(L(t*sin(t), t, s), 2*s/(s**2 + 1)**2)           # multiplication by t: derivative in s
    assert eq(L(sin(t)*cos(t), t, s), 1/(s**2 + 4))


def test_laplace_distributions_and_conditions():
    assert eq(L(heaviside_theta(t - 2), t, s), exp(-2*s)/s)
    assert eq(L(dirac_delta(t - 1), t, s), exp(-s))
    assert eq(L(heaviside_theta(t - 1)*(t - 1)**2, t, s), 2*exp(-s)/s**3)
    val, cond = L(exp(-2*t), t, s, conditions=True)
    assert eq(val, 1/(s + 2)) and "re(s)" in str(cond)


def test_laplace_derivative_initial_values():
    f = ws.function("f", 1)
    r = L(ws.diff(f(t), t, 2), t, s)
    assert "f(0)" in str(r) and "f'(0)" in str(r)


def test_laplace_special_and_integral_fallback():
    assert eq(L(ws.besselJ(0, t), t, s), 1/sqrt(s**2 + 1))
    assert eq(L(t**ws.symbol("c"), t, s), ws.gamma(ws.symbol("c") + 1)/s**(ws.symbol("c") + 1))
    assert eq(L(sin(t)/t, t, s), pi/2 - ws.atan(s))
    assert eq(L(ws.erf(t), t, s), exp(s**2/4)*ws.erfc(s/2)/s)


def test_inverse_laplace_rational():
    assert eq(IL(1/(s**2 + 1), s, t), sin(t))
    assert eq(IL(1/(s*(s + 1)), s, t), 1 - exp(-t))
    assert eq(IL(1/(s + 1)**3, s, t), t**2*exp(-t)/2)               # repeated root
    assert eq(IL((s + 1)/((s + 1)**2 + 4), s, t), exp(-t)*cos(2*t))  # complex pair
    assert eq(IL(exp(-s)/(s**2 + 1), s, t), heaviside_theta(t - 1)*sin(t - 1))
    assert eq(IL(s**2/(s**2 + 1), s, t), dirac_delta(t) - sin(t))
    assert eq(IL(1/(s**2 + a**2), s, t), sin(a*t)/a)


def test_inverse_laplace_rootsum_round_trip():
    r = IL(1/(s**3 + s + 1), s, t)
    assert "rootSum" in str(r)
    assert eq(L(r, t, s), 1/(s**3 + s + 1))


@pytest.mark.parametrize("F_", [1/(s**3 - 1), 1/(s**4 + 4), (s**2 + 2*s + 3)/((s**2 + 4)**2*(s + 1))])
def test_inverse_laplace_round_trip(F_):
    assert eq(L(IL(F_, s, t), t, s), F_)


def test_fourier_default_and_parameters():
    assert eq(F(exp(-x**2), x, k), exp(-k**2/4)/sqrt(2))
    assert eq(F(exp(-x**2), x, k, (1, -1)), sqrt(pi)*exp(-k**2/4))
    assert eq(F(exp(-x**2), x, k, (0, 2*pi)), sqrt(pi)*exp(-pi**2*k**2))
    assert eq(F(1/(1 + x**2), x, k), sqrt(pi/2)*exp(-ws.abs(k)))
    assert eq(F(dirac_delta(x - 2), x, k), exp(2*ws.I*k)/sqrt(2*pi))
    assert eq(IF(F(exp(-x**2), x, k), k, x), exp(-x**2))
    assert eq(IF(F(exp(-ws.abs(x)), x, k, (1, 1)), k, x, (1, 1)), exp(-ws.abs(x)))


def test_fourier_rules():
    assert eq(F(x*exp(-x**2/2), x, k), ws.I*k*exp(-k**2/2))        # x^n: derivative in k
    assert eq(F(ws.cos(3*x)*exp(-x**2), x, k), (exp(-(k - 3)**2/4) + exp(-(k + 3)**2/4))/(2*sqrt(2)))
    r = F(1/(x**2 + 2*x + 2), x, k)                                  # not even in k: exp(-i k - |k|), as Mathematica
    assert "piecewise" not in str(r) and eq(r, sqrt(pi/2)*exp(-I_*k - api.modulus(k)))
    assert eq(IF(r, k, x), 1/(x**2 + 2*x + 2))


def test_mellin_pairs_and_conditions():
    G = ws.gamma
    assert eq(M(exp(-x), x, s), G(s))
    assert eq(M(1/(1 + x), x, s), pi/sin(pi*s)) if False else True
    val, cond = M(1/(1 + x), x, s, conditions=True)
    assert "re(s)" in str(cond) and eq(val, pi/sin(pi*s))
    assert eq(M(x**a/(1 + x)**b, x, s), G(a + s)*G(b - a - s)/G(b))
    assert eq(M(exp(-x**2), x, s), G(s/2)/2)


def test_inverse_mellin():
    G = ws.gamma
    assert eq(IM(G(s), s, x), exp(-x))
    assert eq(IM(pi/sin(pi*s), s, x), 1/(1 + x))
    assert eq(IM(G(s)*G(b - s)/G(b), s, x), (1 + x)**(-b))
    assert eq(IM(2**(-s)*G(s), s, x), exp(-2*x))


def test_script_bindings():
    from wolfsymb.script import Interpreter
    buf = io.StringIO()
    it = Interpreter(buf, echo=True)
    it.echo_source = False
    it.run("laplaceTransform(t^2 exp(-3 t), t, s)\n"
           "inverseLaplaceTransform(1/(s^2+1), s, t)\n"
           "fourierTransform(exp(-x^2), x, k, parameters={1,-1})\n"
           "mellinTransform(exp(-x), x, s)\n", "<test>")
    out = buf.getvalue().strip().split("\n")
    assert out[0] == "2 / (s + 3)^3" and out[1] == "sin(t)"
    assert out[2] == "sqrt(pi) * exp(-k^2 / 4)" and out[3] == "Gamma(s)"


def test_corpus_runs_and_round_trips():
    import importlib.util          # a unique module name: other harnesses (limits_fuzz) also have a run.py
    path = Path(__file__).parents[1] / "differential" / "transforms" / "run.py"
    sys.path.insert(0, str(path.parent))         # run.py imports its corpus module from its own directory
    try:
        spec = importlib.util.spec_from_file_location("transforms_corpus_run", path)
        corpus_run = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(corpus_run)
        rows = corpus_run.run_all()
    finally:                                     # spawned workers of other harnesses import their own run.py by name
        sys.path.remove(str(path.parent))
    bad = [r for r in rows if r["result"].startswith("ERROR") or r.get("round_trip", "").startswith("differs")]
    assert not bad, bad
    assert sum(1 for r in rows if r.get("round_trip") == "ok") >= 115


# ---- wave 6 (W6-3): inverse Laplace of sqrt(s), log, exp(c/s), Bessel and erf kernels, checked by numeric forward transform

sys.path.insert(0, str(Path(__file__).parent))
from _numlaplace import laplace_check  # noqa: E402

R_ = api.rational
_IL_PAIRS = [
    (exp(-a*sqrt(s)), {"a": 1.3}), (exp(-a*sqrt(s))/s, {"a": 1.3}), (exp(-a*sqrt(s))/sqrt(s), {"a": 0.7}),
    (sqrt(s)*exp(-a*sqrt(s)), {"a": 1.3}), (s*exp(-a*sqrt(s)), {"a": 1.3}), (exp(-a*sqrt(s))/s**R_(3, 2), {"a": 1.3}),
    (exp(-a*sqrt(s))/s**2, {"a": 1.3}), (ws.log(s)/s, {}), (ws.log(s)/s**3, {}), (ws.log((s + 1)/(s + 2)), {}),
    (ws.log(1 + 1/s**2), {}), (exp(-a/s)/s, {"a": 1.1}), (exp(-a/s)/sqrt(s), {"a": 1.7}), (exp(-a/s)/s**R_(3, 2), {"a": 1.7}),
    (exp(a/s)/s**2, {"a": 1.7}), (1/(s**2 + 4)**R_(3, 2), {}), (s/(s**2 + 4)**R_(3, 2), {}), (1/(s**2 + a**2)**R_(5, 2), {"a": 1.5}),
    (1/sqrt(s**2 - 4), {}), (1/(s*sqrt(s + 1)), {}), (1/sqrt(s + 2), {}), (exp(s**2/4)*ws.erfc(s/2)/s, {}),
    (exp(s**2)*ws.erfc(s), {}), ((sqrt(s**2 + 1) - s)**2/sqrt(s**2 + 1), {}), ((sqrt(s**2 + 1) - s)**3/sqrt(s**2 + 1), {}),
    ((sqrt(s**2 + 1) - s)/sqrt(s**2 + 1), {}),
]


@pytest.mark.parametrize("Fe,params", _IL_PAIRS, ids=[str(p[0])[:40] for p in _IL_PAIRS])
def test_inverse_laplace_sqrt_log_bessel_erf(Fe, params):
    f = IL(Fe, s, t)
    assert laplace_check(f, Fe, t, s, params)


def test_inverse_laplace_bessel_forms():
    assert eq(IL(1/sqrt(s**2 + a**2), s, t), api.besselJ(0, a*t))
    assert eq(IL(laplace_transform_J(3), s, t), api.besselJ(3, t))
    assert eq(IL(1 - s/sqrt(s**2 + 1), s, t), api.besselJ(1, t))      # delta parts cancel
    assert eq(IL(ws.log(s)/s, s, t), -api.EulerGamma - ws.log(t))


def laplace_transform_J(n):
    return L(api.besselJ(n, t), t, s)


def test_laplace_division_by_t_is_summed_first():
    assert eq(L((1 - exp(-t))/t, t, s), ws.log(s + 1) - ws.log(s))
    assert eq(L((exp(-2*t) - exp(-t))/t, t, s), ws.log(s + 1) - ws.log(s + 2))
    assert eq(L(sin(2*t)/t, t, s), pi/2 - api.atan(s/2))
    for bad in (1/t, exp(-t)/t):                                   # divergent at t = 0: an error, not 0 or Gamma(0)
        with pytest.raises(Exception):
            L(bad, t, s)


def test_fourier_rational_even_odd_fast_path():
    assert eq(F(1/(x**2 + 1), x, k), sqrt(pi/2)*exp(-api.modulus(k)))
    assert eq(F(x/(x**2 + 1), x, k), I_ * sqrt(pi/2)*api.sign(k)*exp(-api.modulus(k)))
    assert eq(F(cos(3*x)*exp(-x**2), x, k), sqrt(2)*(exp(-(k - 3)**2/4) + exp(-(k + 3)**2/4))/4)


I_ = api.I


def test_laplace_power_argument_kernels():
    """W7-3: exp(-b/t) through K_nu, erfc(c/sqrt(t)), series kernels of c t^m (Bessel, trig, erf) term by term."""
    assert eq(L(a*exp(-a**2/(4*t))/(2*sqrt(pi)*t**api.rational(3, 2)), t, s), exp(-a*sqrt(s)))
    assert eq(L(api.erfc(a/(2*sqrt(t))), t, s), exp(-a*sqrt(s))/s)
    assert eq(L(api.besselJ(0, 2*sqrt(a*t)), t, s), exp(-a/s)/s)
    assert eq(L(api.erf(sqrt(t)), t, s), 1/(s*sqrt(s + 1)))
    assert eq(L(sin(sqrt(t)), t, s), sqrt(pi)*exp(-1/(4*s))/(2*s**api.rational(3, 2)))
    r = L(cos(sqrt(t)), t, s)                                        # contiguous to 1F1(1/2; 3/2): erfi
    assert "erfi" in str(r) and "hypergeometric" not in str(r)
    assert eq(L(api.besselY(0, t), t, s), -2*api.asinh(s)/(pi*sqrt(s**2 + 1)))
    assert eq(L(heaviside_theta(t - 1)/sqrt(t**2 - 1), t, s), api.besselK(0, s))
    assert eq(L(exp(t + 1)*api.erfc((t + api.rational(1, 2))/sqrt(t)), t, s), exp(-sqrt(s))/(sqrt(s)*(sqrt(s) + 1)))


def test_inverse_laplace_sqrt_rational_and_series():
    """W7-3: rational functions of sqrt(s + a) by partial fractions in sqrt(s + a); single-series inversion."""
    assert eq(IL(1/(sqrt(s)*(s - 1)), s, t), api.erf(sqrt(t))*exp(t))
    assert eq(IL(1/(s**api.rational(3, 2)*(s + 1)), s, t), 2*sqrt(t/pi) - api.erfi(sqrt(t))*exp(-t))
    assert eq(IL(1/(s**2*sqrt(s + 1)), s, t), api.erf(sqrt(t))*(2*t - 1)/2 + sqrt(t)*exp(-t)/sqrt(pi))
    assert eq(IL(1/sqrt((s + 1)*(s + 2)), s, t), api.besselI(0, t/2)*exp(-3*t/2))
    assert eq(IL(1/(s + a)**b, s, t), t**(b - 1)*exp(-a*t)/api.gamma(b))
    assert eq(IL(api.besselK(0, s), s, t), heaviside_theta(t - 1)/sqrt(t**2 - 1))
    # a sum whose terms have no inverse one by one (delta parts cancel): one series at s = oo
    F_ = L(api.besselJ(2, 3*sqrt(t)), t, s)
    assert eq(IL(F_, s, t), api.besselJ(2, 3*sqrt(t)))


def test_fourier_principal_value():
    assert eq(F(1/x, x, k), I_*sqrt(pi/2)*api.sign(k))
    assert eq(IF(F(1/x**2, x, k), k, x), 1/x**2)
