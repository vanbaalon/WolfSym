"""Kamke-style corpus for the C7 dsolve classes (Riccati, Bernoulli, homogeneous, exact, integrating factors,
Clairaut, second order with rational coefficients: Kovacic cases 1-3, special functions, non-Liouvillian).

Each entry is (name, class, builder, expectation) where builder(Y, D, x) returns the equation as an expression
equal to 0 (Y = y(x), D(k) = k-th derivative) and expectation is "solved" or "unsupported" (what WolfSymb is
expected to do; Mathematica's answer is recorded by run.py)."""

from wolfsymb import rational as R, sqrt, exp, log, sin, cos, tan

def _hg(l, m, n, x):
    """Q in y'' + Q y = 0, the normal form of Gauss's equation with exponent differences l, m, n."""
    return (1 - l**2)/(4*x**2) + (1 - m**2)/(4*(x - 1)**2) + (l**2 + m**2 - n**2 - 1)/(4*x*(x - 1))


def _pull(l, m, n, f, x):
    """Q of y'' + Q y = 0 pulled back from Gauss's normal form by z = f(x): Q(f) f'^2 + {f, x}/2."""
    from wolfsymb import diff, substitute, symbol, together
    z = symbol("wsPullZ")
    f1, f2, f3 = diff(f, x), diff(f, x, 2), diff(f, x, 3)
    return together(substitute(_hg(l, m, n, z), {z: f}) * f1**2 + (f3/f1 - R(3, 2)*(f2/f1)**2)/2)


CASES = [
    # ---- first order: Riccati
    ("ric-tan", "riccati", lambda Y, D, x: D(1) - Y**2 - 1, "solved"),
    ("ric-shift", "riccati", lambda Y, D, x: D(1) - Y**2 + 2*Y - 2, "solved"),
    ("ric-2overx2", "riccati", lambda Y, D, x: D(1) - Y**2 + 2/x**2, "solved"),
    ("ric-euler", "riccati", lambda Y, D, x: D(1) - Y**2 - Y/x + 3/x**2, "solved"),
    ("ric-hermite", "riccati", lambda Y, D, x: D(1) + Y**2 - x**2 + 1, "solved"),
    ("ric-x2y2", "riccati", lambda Y, D, x: D(1) - x**2 - Y**2, "solved"),
    ("ric-airy", "riccati", lambda Y, D, x: D(1) - Y**2 + x, "solved"),
    ("ric-expcoef", "riccati", lambda Y, D, x: D(1) - exp(x)*Y**2 + Y - exp(-x), "solved"),
    ("ric-spherical", "riccati", lambda Y, D, x: D(1) + Y**2 + 2*Y/x + 1, "solved"),
    # ---- Bernoulli
    ("ber-n3", "bernoulli", lambda Y, D, x: D(1) + Y - x*Y**3, "solved"),
    ("ber-n2", "bernoulli", lambda Y, D, x: D(1) - Y/x - Y**2, "solved"),
    ("ber-neg1", "bernoulli", lambda Y, D, x: D(1) - Y/(2*x) - x**2/(2*Y), "solved"),
    ("ber-sqrt", "bernoulli", lambda Y, D, x: D(1) - Y - x*sqrt(Y), "solved"),
    ("ber-log", "bernoulli", lambda Y, D, x: x*D(1) + Y - x**2*Y**2*log(x), "solved"),
    ("ber-n32", "bernoulli", lambda Y, D, x: D(1) - 2*Y/x - x*Y**R(3, 2), "solved"),
    # ---- homogeneous
    ("hom-quad", "homogeneous", lambda Y, D, x: D(1) - (x**2 + Y**2)/(x*Y), "solved"),
    ("hom-tan", "homogeneous", lambda Y, D, x: D(1) - Y/x - tan(Y/x), "solved"),
    ("hom-sqrt", "homogeneous", lambda Y, D, x: x*D(1) - Y - sqrt(x**2 + Y**2), "solved"),
    ("hom-ratio", "homogeneous", lambda Y, D, x: D(1) - (Y - x)/(Y + x), "solved"),
    ("hom-log", "homogeneous", lambda Y, D, x: x*D(1) - Y*log(Y/x), "solved"),
    ("hom-quad2", "homogeneous", lambda Y, D, x: x**2*D(1) - Y**2 - 2*x*Y, "solved"),
    # ---- exact and integrating factors
    ("exa-poly", "exact", lambda Y, D, x: (2*x*Y + 3) + (x**2 - 1)*D(1), "solved"),
    ("exa-exp", "exact", lambda Y, D, x: (Y*cos(x) + 2*x*exp(Y)) + (sin(x) + x**2*exp(Y) - 1)*D(1), "solved"),
    ("exa-cubic", "exact", lambda Y, D, x: (3*x**2*Y + Y**3) + (x**3 + 3*x*Y**2)*D(1), "solved"),
    ("mu-xy", "intfactor", lambda Y, D, x: (3*x*Y + Y**2) + (x**2 + x*Y)*D(1), "solved"),
    ("mu-x", "intfactor", lambda Y, D, x: (x**2 + Y**2 + x) + x*Y*D(1), "solved"),
    ("mu-y", "intfactor", lambda Y, D, x: Y + (2*x*Y - exp(-2*Y))*D(1), "solved"),
    ("mu-power", "intfactor", lambda Y, D, x: (2*Y**2 + 3*x*Y) + (x*Y + 2*x**2)*D(1), "solved"),
    ("mu-1overx2", "intfactor", lambda Y, D, x: Y + (x**2*Y - x)*D(1), "solved"),
    ("mu-xplusy", "intfactor", lambda Y, D, x: (x + Y + 1) + (x - Y + 3)*D(1), "solved"),
    # ---- Clairaut
    ("cla-quad", "clairaut", lambda Y, D, x: Y - x*D(1) - D(1)**2, "solved"),
    ("cla-cubic", "clairaut", lambda Y, D, x: Y - x*D(1) + D(1)**3, "solved"),
    # ---- second order: polynomial and Kovacic case 1
    ("hermite2", "kov1", lambda Y, D, x: D(2) - 2*x*D(1) + 4*Y, "solved"),
    ("hermite3", "kov1", lambda Y, D, x: D(2) - 2*x*D(1) + 6*Y, "solved"),
    ("legendre2", "kov1", lambda Y, D, x: (1 - x**2)*D(2) - 2*x*D(1) + 6*Y, "solved"),
    ("legendre3", "kov1", lambda Y, D, x: (1 - x**2)*D(2) - 2*x*D(1) + 12*Y, "solved"),
    ("laguerre2", "kov1", lambda Y, D, x: x*D(2) + (1 - x)*D(1) + 2*Y, "solved"),
    ("chebyshev3", "kov1", lambda Y, D, x: (1 - x**2)*D(2) - x*D(1) + 9*Y, "solved"),
    ("sph-bessel0", "kov1", lambda Y, D, x: x*D(2) + 2*D(1) + x*Y, "solved"),
    ("sph-bessel1", "kov1", lambda Y, D, x: x**2*D(2) + 2*x*D(1) + (x**2 - 2)*Y, "solved"),
    ("sph-bessel2", "kov1", lambda Y, D, x: D(2) + (1 - 6/x**2)*Y, "solved"),
    ("mod-sph-bessel", "kov1", lambda Y, D, x: D(2) - (1 + 2/x**2)*Y, "solved"),
    ("bessel-half", "kov1", lambda Y, D, x: x**2*D(2) + x*D(1) + (x**2 - R(1, 4))*Y, "solved"),
    ("bessel-3half", "kov1", lambda Y, D, x: x**2*D(2) + x*D(1) + (x**2 - R(9, 4))*Y, "solved"),
    ("mod-bessel-half", "kov1", lambda Y, D, x: x**2*D(2) + x*D(1) - (x**2 + R(1, 4))*Y, "solved"),
    ("kamke-xex", "kov1", lambda Y, D, x: x**2*D(2) - x*(x + 2)*D(1) + (x + 2)*Y, "solved"),
    ("kamke-exp2", "kov1", lambda Y, D, x: x*D(2) - (2*x + 1)*D(1) + (x + 1)*Y, "solved"),
    ("gauss-poles-i", "kov1", lambda Y, D, x: (x**2 + 1)*D(2) - 2*Y, "solved"),
    ("gauss-pole-i2", "kov1", lambda Y, D, x: (1 + x**2)**2*D(2) + 2*x*(1 + x**2)*D(1) + Y, "solved"),
    ("integral-erf", "kov1", lambda Y, D, x: D(2) + x*D(1) + Y, "solved"),
    ("integral-nonelem", "kov1", lambda Y, D, x: D(2) - x*D(1) + Y, "solved"),
    ("harmonic-damped", "kov1", lambda Y, D, x: D(2) + 2*D(1)/x + (1 + 1/x**2)*Y, "solved"),
    ("euler-rat", "kov1", lambda Y, D, x: x**2*D(2) - 2*Y, "solved"),
    # ---- Kovacic case 2 and 3
    ("kov3-textbook", "kov3", lambda Y, D, x: D(2) - (R(-3, 16)/x**2 - R(2, 9)/(x - 1)**2 + R(3, 16)/(x*(x - 1)))*Y, "solved"),
    ("kov2-dihedral-1", "kov2", lambda Y, D, x: D(2) + _hg(R(1, 2), R(1, 2), R(1, 3), x)*Y, "solved"),
    ("kov2-dihedral-2", "kov2", lambda Y, D, x: D(2) + _hg(R(1, 2), R(1, 2), R(2, 3), x)*Y, "solved"),
    ("kov2-gauss", "kov2", lambda Y, D, x: x*(1 - x)*D(2) + (R(1, 2) - 2*x)*D(1) - R(2, 9)*Y, "solved"),
    ("bessel-sqrt", "special", lambda Y, D, x: x*D(2) - Y, "solved"),
    ("kov3-tetra", "kov3", lambda Y, D, x: D(2) + _hg(R(1, 2), R(1, 3), R(1, 3), x)*Y, "unsupported"),
    ("kov3-octa", "kov3", lambda Y, D, x: D(2) + _hg(R(1, 2), R(1, 3), R(1, 4), x)*Y, "unsupported"),
    ("kov3-icosa", "kov3", lambda Y, D, x: D(2) + _hg(R(1, 2), R(1, 3), R(1, 5), x)*Y, "unsupported"),
    # ---- special functions and non-Liouvillian
    ("airy", "special", lambda Y, D, x: D(2) - x*Y, "solved"),
    ("airy-shift", "special", lambda Y, D, x: D(2) - (x + 1)*Y, "solved"),
    ("bessel0", "special", lambda Y, D, x: x*D(2) + D(1) + x*Y, "solved"),
    ("bessel-third", "special", lambda Y, D, x: x**2*D(2) + x*D(1) + (x**2 - R(1, 9))*Y, "solved"),
    ("weber", "none", lambda Y, D, x: D(2) - x**2*Y, "unsupported"),
    ("weber2", "none", lambda Y, D, x: D(2) + (x**2 + 1)*Y, "unsupported"),
    ("special-x3", "special", lambda Y, D, x: D(2) - x**3*Y, "solved"),
    ("none-1overx6", "none", lambda Y, D, x: D(2) - Y/x**6 , "unsupported"),
    # ---- wave 7 (W7-3): special-function classes where Mathematica returns ParabolicCylinderD, WhittakerM/W,
    # HypergeometricU, LegendreP/Q, EllipticK, BesselJ of x^k or exp(x), AiryAi after a gauge; Kovacic case 3 with
    # a Klein pullback (Mathematica: exp(int Root[...]) and an inactive integral)
    ("weber-delta2", "weber", lambda Y, D, x: D(2) - (x**2 + 2)*Y, "solved"),
    ("weber-shift", "weber", lambda Y, D, x: D(2) - (x**2 + 2*x + 3)*Y, "solved"),
    ("weber-neg", "weber", lambda Y, D, x: D(2) + (x**2 - 3)*Y, "solved"),
    ("weber-gauge", "weber", lambda Y, D, x: D(2) + 2*x*D(1) + (2*x**2 + 3)*Y, "solved"),
    ("hermite-half", "weber", lambda Y, D, x: D(2) - 2*x*D(1) + Y, "solved"),
    ("hermite-nu", "weber", lambda Y, D, x: D(2) - 2*x*D(1) + R(2, 3)*Y, "solved"),
    ("whit-1", "whittaker", lambda Y, D, x: D(2) - (R(1, 4) - 1/(2*x) + 2/x**2)*Y, "solved"),
    ("whit-2", "whittaker", lambda Y, D, x: x**2*D(2) + (-x**2/4 + x + R(1, 4) - R(1, 9))*Y, "solved"),
    ("coulomb", "whittaker", lambda Y, D, x: D(2) + (1 - 2/x - 2/x**2)*Y, "solved"),
    ("kummer-1", "kummer", lambda Y, D, x: x*D(2) + (R(1, 2) - x)*D(1) - R(1, 3)*Y, "solved"),
    ("kummer-2", "kummer", lambda Y, D, x: x*D(2) + (2 - x)*D(1) - R(1, 2)*Y, "solved"),
    ("kummer-shift", "kummer", lambda Y, D, x: (x - 1)*D(2) + (R(1, 2) - (x - 1))*D(1) - R(1, 3)*Y, "solved"),
    ("laguerre-half", "kummer", lambda Y, D, x: x*D(2) + (1 - x)*D(1) + R(1, 2)*Y, "solved"),
    ("gauss-K", "gauss", lambda Y, D, x: x*(1 - x)*D(2) + (1 - 2*x)*D(1) - R(1, 4)*Y, "solved"),
    ("gauss-irr", "gauss", lambda Y, D, x: x*(1 - x)*D(2) + (1 - 3*x)*D(1) - R(1, 2)*Y, "solved"),
    ("gauss-shift", "gauss", lambda Y, D, x: (x**2 - 1)*D(2) + (2*x + R(1, 3))*D(1) - R(2, 9)*Y, "solved"),
    ("legendre-half", "legendre", lambda Y, D, x: (1 - x**2)*D(2) - 2*x*D(1) + R(3, 4)*Y, "solved"),
    ("legendre-assoc", "legendre", lambda Y, D, x: (1 - x**2)*D(2) - 2*x*D(1) + (R(3, 4) - 1/(1 - x**2))*Y, "solved"),
    ("gegen-third", "legendre", lambda Y, D, x: (1 - x**2)*D(2) - 3*x*D(1) + R(1, 3)*Y, "solved"),
    ("cheb-third", "legendre", lambda Y, D, x: (1 - x**2)*D(2) - x*D(1) + R(1, 9)*Y, "solved"),
    ("bessel-x2", "bessel", lambda Y, D, x: x**2*D(2) + x*D(1) + (4*x**4 - R(4, 9))*Y, "solved"),
    ("bessel-J1x", "bessel", lambda Y, D, x: x*D(2) + 3*D(1) + x*Y, "solved"),
    ("bessel-xJ1", "bessel", lambda Y, D, x: x*D(2) - D(1) + x*Y, "solved"),
    ("bessel-sqrtx", "bessel", lambda Y, D, x: x*D(2) + D(1) + Y, "solved"),
    ("bessel-I13", "bessel", lambda Y, D, x: D(2) + D(1)/x - (1 + 1/(9*x**2))*Y, "solved"),
    ("bessel-gen", "bessel", lambda Y, D, x: x**2*D(2) + 3*x*D(1) + (1 + x)*Y, "solved"),
    ("bessel-exp", "expcoef", lambda Y, D, x: D(2) + (exp(2*x) - R(1, 9))*Y, "solved"),
    ("bessel-exp2", "expcoef", lambda Y, D, x: D(2) + (exp(x) - 1)*Y, "solved"),
    ("airy-damped", "airy", lambda Y, D, x: D(2) + D(1) + x*Y, "solved"),
    ("airy-lin", "airy", lambda Y, D, x: D(2) + (2*x + 3)*Y, "solved"),
    ("airy-gauge", "airy", lambda Y, D, x: D(2) - 2*x*D(1) + (x**2 - 1 + x)*Y, "solved"),
    ("kov3-klein-tetra", "kov3", lambda Y, D, x: D(2) + _pull(R(1, 2), R(1, 3), R(1, 3), 4*x*(1 - x), x)*Y, "solved"),
    ("kov3-klein-octa", "kov3", lambda Y, D, x: D(2) + _pull(R(1, 2), R(1, 3), R(1, 4), 4*x*(1 - x), x)*Y, "solved"),
    ("kov3-klein-icosa", "kov3", lambda Y, D, x: D(2) + _pull(R(1, 2), R(1, 3), R(1, 5), 4*x*(1 - x), x)*Y, "solved"),
    ("kov3-klein-octa-i", "kov3", lambda Y, D, x: D(2) + _pull(R(1, 2), R(1, 3), R(1, 4), (x**2 + 1)/(2*x), x)*Y, "solved"),
]

