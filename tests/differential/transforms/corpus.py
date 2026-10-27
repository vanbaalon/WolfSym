"""Integral-transform corpus (core plan C7, agent W4-3): ~85 pairs in Python syntax of the wolfsymb API.

Each entry is (kind, expression): kind L = Laplace t -> s, IL = inverse Laplace s -> t, F = Fourier x -> k with the
optional FourierParameters (a, b), IF = inverse Fourier k -> x, M = Mellin x -> s, IM = inverse Mellin s -> x.
"""
from wolfsymb import *
from wolfsymb.transforms import dirac_delta, heaviside_theta

t, s, x, k, a, b, w = symbols("t s x k a b w")
th = heaviside_theta
dd = dirac_delta

CASES = []


def add(kind, expr, params=None):
    CASES.append((kind, expr, params))


# ---- Laplace: f(t) -> F(s)
for f in [1, t, t**3, 3*t**2 + 2*t + 1, exp(-2*t), exp(3*t), t**2*exp(-3*t), t**4*exp(t), sin(3*t), cos(2*t), sinh(2*t),
          cosh(3*t), exp(-t)*sin(2*t), exp(-t)*cos(2*t), t*sin(t), t*cos(2*t), t**2*sin(t), sin(t)*cos(t), sin(t)**2,
          sin(t + 1), sqrt(t), 1/sqrt(t), t**rational(3, 2), erf(t), besselJ(0, t), besselJ(1, t), besselI(0, t),
          th(t - 2), th(t - 1)*(t - 1)**2, th(t - 3)*exp(-t), dd(t - 1), dd(t), sin(t)/t, log(t),
          exp(-a*t)*sin(w*t), t**3*exp(-a*t), cos(w*t), sinh(a*t)]:
    add("L", f)

# ---- inverse Laplace: F(s) -> f(t)
for F in [1/s, 1/s**2, 1/(s + 2), 1/(s**2 + 1), s/(s**2 + 4), 1/(s**2 - 1), 1/(s*(s + 1)), 1/(s + 1)**3,
          (s + 1)/((s + 1)**2 + 4), 1/(s**2*(s + 1)**2*(s**2 + s + 1)), 1/(s**3 + s + 1), 1/(s**3 - 1), 1/(s**4 + 4),
          1/(s**2 + a**2), 1/(s - a)**2, exp(-2*s)/s, exp(-s)/(s**2 + 1), (s**2 + 1)/(s**2 + 2*s + 5), s**2/(s**2 + 1),
          1/sqrt(s), s**rational(-3, 2), 1/sqrt(s**2 + 1), (s**2 + 2*s + 3)/((s**2 + 4)**2*(s + 1)), 3/(s**2 + 2*s + 10),
          (s**3 + 1)/(s**2*(s**2 + 1)), 1/(s**4 - 1), 1/(s**2 + 1)**2, s/(s**2 + 1)**2, 1/(s**3 + 1),
          (2*s + 3)/(s**2 + 4*s + 13), exp(-3*s)*(s + 1)/(s**2 + 1), 1/(s**5 + s + 1), s/(s**2 - a**2)]:
    add("IL", F)

# ---- Fourier: f(x) -> F(k), default and non-default parameters
for f in [exp(-x**2), exp(-x**2/2), exp(-3*x**2), x*exp(-x**2), x**2*exp(-x**2), exp(-abs(x)), exp(-2*abs(x)),
          1/(1 + x**2), 1/(4 + x**2), x/(1 + x**2), 1/(1 + x**2)**2, th(x)*exp(-x), th(x)*exp(-2*x), dd(x - 2),
          cos(3*x)*exp(-x**2), 1/(x**2 + 2*x + 2), exp(-a*x**2), x**2/(x**2 + 1)**2, sign(x), 1/(x**4 + 1)]:
    add("F", f)
add("F", exp(-x**2), (1, -1))
add("F", 1/(1 + x**2), (1, 1))
add("F", exp(-x**2), (0, 2*pi))
add("F", exp(-abs(x)), (-1, 1))

# ---- inverse Fourier: F(k) -> f(x)
for F in [exp(-k**2/4), exp(-k**2), 1/(1 + k**2), 1/(k**2 + 4), exp(-abs(k)), 1/(1 + k**2)**2, k*exp(-k**2/4)]:
    add("IF", F)
add("IF", exp(-k**2/4), (1, -1))

# ---- Mellin: f(x) -> M(s)
for f in [exp(-x), exp(-2*x), exp(-x**2), 1/(1 + x), 1/(1 + x)**2, 1/(1 + x**2), x**a/(1 + x)**b, log(1 + x), sin(x),
          cos(x), sqrt(x)*exp(-x), atan(x), erfc(x), x*exp(-x)]:
    add("M", f)

# ---- inverse Mellin: M(s) -> f(x)
for F in [gamma(s), gamma(s + 2), pi/sin(pi*s), gamma(s)*gamma(b - s)/gamma(b), 2**(-s)*gamma(s), pi/(2*sin(pi*s/2)),
          gamma(s)*sin(pi*s/2)]:
    add("IM", F)

# ---- wave 6 (W6-3): inverse Laplace pairs with sqrt(s), log, exp(c/s), Bessel and erf kernels (indices 124 on)
for F in [exp(-a*sqrt(s)), exp(-a*sqrt(s))/s, exp(-a*sqrt(s))/sqrt(s), sqrt(s)*exp(-a*sqrt(s)), exp(-a*sqrt(s))/s**rational(3, 2),
          log(s)/s, log(s)/s**3, log((s + 1)/(s + 2)), log(1 + 1/s**2), exp(-a/s)/s, exp(-a/s)/sqrt(s), exp(a/s)/s**2,
          1/(s**2 + a**2)**rational(3, 2), s/(s**2 + a**2)**rational(3, 2), (sqrt(s**2 + 1) - s)**2/sqrt(s**2 + 1),
          (sqrt(s**2 + 1) - s)**3/sqrt(s**2 + 1), 1/sqrt(s**2 - a**2), 1/sqrt(s + a), 1/(s*sqrt(s + 1)),
          exp(s**2/4)*erfc(s/2)/s, exp(s**2)*erfc(s)]:
    add("IL", F)

# ---- wave 7 (W7-3): forward Laplace of the power-argument kernels (series kernels, exp(-b/t), erfc(c/sqrt(t))),
# inverse Laplace of functions rational in sqrt(s + a), single-series (Meijer-G) inversion, shifts, principal values
for f in [a*exp(-a**2/(4*t))/(2*sqrt(pi)*t**rational(3, 2)), erfc(a/(2*sqrt(t))), exp(-a**2/(4*t))/sqrt(pi*t),
          besselJ(0, 2*sqrt(a*t)), cos(2*sqrt(a*t))/sqrt(pi*t), besselI(1, 2*sqrt(a*t))*sqrt(t/a), erf(sqrt(t)),
          sin(sqrt(t)), cos(sqrt(t)), sinh(sqrt(t))/sqrt(t), sqrt(t)*exp(-1/t), exp(t)*erf(sqrt(t)), besselJ(2, 3*sqrt(t)),
          besselY(0, t), log(t)**2, erfc(sqrt(t)), t*erfc(a/(2*sqrt(t))), sqrt(t)*besselJ(1, 2*sqrt(t))]:
    add("L", f)
for F in [1/(sqrt(s)*(s - 1)), 1/(sqrt(s) + 1), 1/(s**rational(3, 2)*(s + 1)), sqrt(s)/(s + 1), 1/(s*(sqrt(s) + 2)),
          1/(s**2*sqrt(s + 1)), exp(-sqrt(s))/(sqrt(s)*(sqrt(s) + 1)), exp(-a/s)/s**b, 1/(s + a)**b,
          1/sqrt((s + 1)*(s + 2)), (s**2 + 1)**rational(-1, 3), besselK(0, s)]:
    add("IL", F)
for f in [1/x, 1/x**2]:
    add("F", f)
