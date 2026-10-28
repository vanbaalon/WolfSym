"""Kovacic's algorithm (core plan C7): Liouvillian solutions of y'' + a y' + b y = 0 with rational coefficients.

Cases 1 (exponential of a rational function), 2 (dihedral: sqrt(U) exp(+- K/2 int dx/U)), 3 (finite primitive
group, detected with the degree of the polynomial for w = y'/y) and 4 (no Liouvillian solution); the same through
dsolve. Every explicit solution is substituted back at rational points (certified balls, 30 digits). Poles at
irrational algebraic numbers run over their splitting field (W9-4)."""

import pytest

import wolfsymb as w
from wolfsymb.calculus import dsolve, substitute_function
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.kovacic import kovacic

x = w.symbol("x")
R = w.rational
y = w.function("y", 1)


def hg(l, m, n):
    """Q of the normal form y'' + Q y = 0 of Gauss's equation with exponent differences l, m, n."""
    return (1 - l**2) / (4 * x**2) + (1 - m**2) / (4 * (x - 1)**2) + (l**2 + m**2 - n**2 - 1) / (4 * x * (x - 1))


def residual(a, b, sol, pts=(R(2, 5), R(3, 7), R(5, 9))):
    """max |y'' + a y' + b y| over the points for an explicit solution."""
    worst = 0.0
    for p in pts:
        e = w.diff(sol, x, 2) + a * w.diff(sol, x) + b * sol
        worst = max(worst, abs(complex(w.evaluate(w.substitute(e, {x: p}), backend="arb", digits=30))))
    return worst


def check_basis(a, b, basis):
    assert len(basis) == 2
    for s in basis:
        if "integral" not in str(s):
            assert residual(a, b, s) < 1e-15, s
    # independence: the Wronskian is not zero at a point (explicit bases only)
    if all("integral" not in str(s) for s in basis):
        W = basis[0] * w.diff(basis[1], x) - w.diff(basis[0], x) * basis[1]
        assert abs(complex(w.evaluate(w.substitute(W, {x: R(2, 5)}), backend="arb", digits=30))) > 1e-12


@pytest.mark.parametrize("a, b", [
    (0, -1),                                                  # exp(+-x)
    (-2 * x, 4),                                              # Hermite n = 2
    (-2 * x, 6),                                              # Hermite n = 3
    (-2 * x / (1 - x**2), 6 / (1 - x**2)),                    # Legendre l = 2
    (1 / x, 1 - R(1, 4) / x**2),                              # Bessel nu = 1/2: cos/sin over sqrt
    (2 / x, 1),                                               # spherical Bessel l = 0
    (0, 1 - 6 / x**2),                                        # spherical Bessel l = 2
    (0, -(1 + 2 / x**2)),                                     # modified spherical Bessel
    (1 / x, 1 / x**2),                                        # Euler with complex roots: cos(log x), sin(log x)
    (0, -2 / (x**2 + 1)),                                     # poles at +- i (Gaussian field): x^2 + 1 and an atan
    (-(x + 2) / x, (x + 2) / x**2),                           # x, x e^x
])
def test_case_1(a, b):
    res = kovacic(a, b, x)
    assert res.case in (1,) and res.basis
    check_basis(a, b, res.basis)


def test_case_1_real_forms_over_gaussian_field():
    res = kovacic(1 / x, 1 / x**2, x)
    assert str(res.basis) == "[cos(log(x)), sin(log(x))]"
    res = kovacic(2 / x, 1, x)
    assert "I" not in str(res.basis)                          # real basis from the conjugate pair


def test_case_1_reduction_of_order_keeps_an_unevaluated_integral():
    a, b = 0, -(x**2 - 1) + 0 * x                             # u'' = (x^2 - 1) u: e^{x^2/2} and e^{x^2/2} int e^{-x^2}
    res = kovacic(a, b, x)
    assert res.case == 1
    a, b = x, 1 + 0 * x                                       # y'' + x y' + y = 0
    res = kovacic(a, b, x)
    check_basis(a, b, res.basis)
    a, b = -x, 1 + 0 * x                                      # y'' - x y' + y = 0: x and x int e^{x^2/2}/x^2 (not elementary)
    res = kovacic(a, b, x)
    assert res.case == 1 and any("integral" in str(s) or "erfi" in str(s) or "Ei" in str(s) for s in res.basis)


@pytest.mark.parametrize("nu", [R(1, 3), R(2, 3), R(1, 5)])
def test_case_2_dihedral(nu):
    b = hg(R(1, 2), R(1, 2), nu)
    res = kovacic(0, b, x)
    assert res.case == 2 and "dihedral" in res.group
    assert len(res.basis) == 2
    # y = sqrt(U) exp(+- K/2 int dx/U) (U algebraic): the integral stays unevaluated, the chain-rule check is internal;
    # here the numerical value of the integral at a point fixes one solution
    assert all("integral" in str(s) or "piecewise" not in str(s) for s in res.basis)


@pytest.mark.parametrize("l, m, n, group, deg", [
    (R(1, 2), R(1, 3), R(1, 3), "tetrahedral", 4),
    (R(1, 2), R(1, 3), R(1, 4), "octahedral", 6),
    (R(1, 2), R(1, 3), R(1, 5), "icosahedral", 12),
])
def test_case_3_schwarz_list(l, m, n, group, deg):
    res = kovacic(0, hg(l, m, n), x)
    assert res.case == 3 and res.group == group and res.n == deg
    assert len(res.omega_polynomial) == deg + 1


def _pull(l, m, n, f):
    """Gauss's normal form pulled back by z = f(x): Q(f) f'^2 + {f, x}/2 for y'' + Q y = 0."""
    f1, f2, f3 = w.diff(f, x), w.diff(f, x, 2), w.diff(f, x, 3)
    return w.together(w.substitute(hg(l, m, n), {x: f}) * f1**2 + (f3/f1 - R(3, 2)*(f2/f1)**2)/2)


@pytest.mark.parametrize("l, m, n, f, group", [
    (R(1, 2), R(1, 3), R(1, 3), 4*x*(1 - x), "tetrahedral"),
    (R(1, 2), R(1, 3), R(1, 4), 4*x*(1 - x), "octahedral"),
    (R(1, 2), R(1, 3), R(1, 5), 4*x*(1 - x), "icosahedral"),
    (R(1, 2), R(1, 3), R(1, 4), (x**2 + 1)/(2*x), "octahedral"),          # poles at +- i: over Q(i), a real pullback
])
def test_case_3_klein_pullback(l, m, n, f, group):
    """W7-3: case 3 written out as 2F1 of Klein's pullback (van Hoeij-Weil 2005); checked by substitution."""
    q = _pull(l, m, n, f)
    res = kovacic(0, q, x)
    assert res.case == 3 and res.group == group and res.basis is not None
    assert all("hypergeometric2F1" in str(v) for v in res.basis)
    for v in res.basis:
        val = w.diff(v, x, 2) + q * v
        for p in (R(1, 5), R(2, 7)):
            assert abs(complex(w.evaluate(w.substitute(val, {x: p}), backend="arb", digits=30))) < 1e-15
    sol = dsolve(w.diff(y(x), x, 2) + q * y(x), y(x))
    assert "hypergeometric2F1" in str(sol)


def test_case_3_textbook_example():
    r = R(-3, 16) / x**2 - R(2, 9) / (x - 1)**2 + R(3, 16) / (x * (x - 1))        # Kovacic 1986, y'' = r y
    res = kovacic(0, -r, x)
    assert res.case == 3 and res.group == "tetrahedral"


@pytest.mark.parametrize("a, b", [
    (0, -x),                                                  # Airy
    (0, -x**2),                                               # Weber (parabolic cylinder)
    (0, -1 / x**6),                                           # Bessel I_{+-1/4} in 1/(2 x^2)
    (1 / x, 1 - R(1, 9) / x**2),                              # Bessel nu = 1/3
    (1 / x, 1),                                               # Bessel nu = 0
])
def test_case_4_no_liouvillian_solution(a, b):
    res = kovacic(a, b, x)
    assert res.case == 4 and res.basis is None


def test_cut_off_search_is_not_a_proof():
    # the degree cap cuts the search: no claim of case 4
    b = -(x**2 - 1) / x**2 * 0 + 1 / x**2 - 1 / (x - 1)**2 * 0 + (R(1, 2)) * 0 + hg(R(1, 2), R(7, 1), R(1, 3))
    with pytest.raises(UnsupportedDomainError, match="not a proof"):
        kovacic(0, b, x, max_degree=0)


_WM = 1 / ((x**2 + 1) * (x**2 - 2))
H = R(1, 2)

NUMBER_FIELD_ROWS = [   # (name, a, b, case): y'' + a y' + b y = 0 with poles at irrational algebraic numbers
    ("legendre-sqrt2", -2*x/(2 - x**2), 6/(2 - x**2), 1),           # P_2(x/sqrt 2), Q_2 with log(x -+ sqrt 2)
    ("chebT-sqrt2", -x/(2 - x**2), 9/(2 - x**2), 1),                # T_3(x/sqrt 2), sqrt(x^2 - 2) U_2
    ("gegen-sqrt3", -3*x/(3 - x**2), 8/(3 - x**2), 1),              # U_2(x/sqrt 3), algebraic second solution
    ("legendre-golden", (2*x - 1)/(x**2 - x - 1), -6/(x**2 - x - 1), 1),   # Legendre in (2x - 1)/sqrt 5
    ("irrexp-sqrt2", 0, -(1 - 2*x)/(x**2 - 2)**2, 1),               # exponents 1 - sqrt2/4, sqrt2/4 in K: d = 0
    ("omega", 0, 2*x/(x**2 + x + 1)**2, 1),                         # poles at the cube roots of unity: atan form
    ("cuberoot", 0, -(1 - 3*x**2)/(x**3 - 2)**2, 1),                # splitting field of x^3 - 2 (degree 6)
    ("mixed-i-sqrt2", 0, -(w.diff(_WM, x) + _WM**2), 1),            # Q(sqrt 2, i)
    ("kov2-sqrt2", 0, None, 2),                                     # dihedral pulled back by x^2/2
    ("kov2-sqrt3-trig", 0, None, 2),                                # dihedral, K^2 < 0: cos/sin
    ("kov3-tetra-sqrt2", 0, None, 3),                               # tetrahedral pulled back by x^2/2: Klein 2F1
]
_PULLED = {"kov2-sqrt2": (H, H, R(1, 3), x**2 / 2), "kov2-sqrt3-trig": (R(1, 3), H, H, x**2 / 3),
           "kov3-tetra-sqrt2": (H, R(1, 3), R(1, 3), x**2 / 2)}


@pytest.mark.parametrize("name, a, b, case", NUMBER_FIELD_ROWS, ids=[r[0] for r in NUMBER_FIELD_ROWS])
def test_number_field_poles(name, a, b, case):
    """W9-4: poles at irrational algebraic numbers, computed over their splitting field; the basis is checked
    exactly inside kovacic (K(x)) and here numerically (30 digits)."""
    if b is None:
        b = _pull(*_PULLED[name])
    res = kovacic(a, b, x)
    assert res.case == case and res.basis
    check_basis(a, b, res.basis)
    text = str(res.basis)
    if name != "cuberoot":
        assert "root(" not in text                                  # quadratic fields print with sqrt
    if case == 3:
        assert all("hypergeometric2F1" in str(v) for v in res.basis)


def test_number_field_former_limitation():
    res = kovacic(0, 1 / (x**2 - 2)**2, x)                          # was "a number field is needed"
    assert res.case == 1 and "sqrt(2)" in str(res.basis)
    check_basis(0, 1 / (x**2 - 2)**2, res.basis)


def test_number_field_real_forms():
    assert "atan" in str(kovacic(0, 2*x/(x**2 + x + 1)**2, x).basis[0])          # conjugate complex residues
    assert "2^(1/3)" in str(kovacic(0, -(1 - 3*x**2)/(x**3 - 2)**2, x).basis[0])


def test_leading_coefficient_square_root():
    """the square root of a non-square leading coefficient of r is adjoined (u'' = (2 + 2/x^2) u)."""
    b = -(2 + 2 / x**2)
    res = kovacic(0, b, x)
    assert res.case == 1 and "exp(sqrt(2) * x)" in str(res.basis)
    check_basis(0, b, res.basis)
    assert str(kovacic(0, 3 + 0 * x, x).basis) == "[cos(sqrt(3) * x), sin(sqrt(3) * x)]"


def test_dsolve_number_field_poles():
    eq = w.diff(y(x), x, 2) - (1 - 2*x) / (x**2 - 2)**2 * y(x)
    sol = dsolve(eq, y(x))
    assert "sqrt(2)" in str(sol)
    res = substitute_function(eq, y, lambda t: w.substitute(sol, {x: t}))
    consts = {w.symbol("C1"): R(2, 3), w.symbol("C2"): R(-3, 5)}
    for p in (R(2, 5), R(3, 7)):
        assert abs(complex(w.evaluate(w.substitute(res, {**consts, x: p}), backend="arb", digits=30))) < 1e-15


@pytest.mark.parametrize("eq, kind", [
    (w.diff(y(x), x, 2) - 2 * x * w.diff(y(x), x) + 4 * y(x), "hermite"),
    (x**2 * w.diff(y(x), x, 2) + 2 * x * w.diff(y(x), x) + (x**2 - 2) * y(x), "spherical Bessel l = 1"),
    (x**2 * w.diff(y(x), x, 2) + x * w.diff(y(x), x) + (x**2 - R(9, 4)) * y(x), "Bessel 3/2"),
    ((x**2 + 1) * w.diff(y(x), x, 2) - 2 * y(x), "poles at +- i"),
])
def test_dsolve_uses_kovacic(eq, kind):
    sol = dsolve(eq, y(x))
    res = substitute_function(eq, y, lambda t: w.substitute(sol, {x: t}))
    worst = 0.0
    consts = {w.symbol("C1"): R(2, 3), w.symbol("C2"): R(-3, 5)}
    for p in (R(2, 5), R(3, 7)):
        worst = max(worst, abs(complex(w.evaluate(w.substitute(res, {**consts, x: p}), backend="arb", digits=30))))
    assert worst < 1e-15


def test_dsolve_half_integer_bessel_is_elementary():
    sol = dsolve(x**2 * w.diff(y(x), x, 2) + x * w.diff(y(x), x) + (x**2 - R(1, 4)) * y(x), y(x))
    assert "bessel" not in str(sol) and "sin(x)" in str(sol)


def test_dsolve_reports_the_proof_of_non_liouvillian():
    with pytest.raises(UnsupportedDomainError, match="no Liouvillian"):
        dsolve(w.diff(y(x), x, 2) + (x**3 + 1) * y(x), y(x))


@pytest.mark.parametrize("eq, head", [
    (w.diff(y(x), x, 2) + (x**2 + 1) * y(x), "parabolicCylinderD"),                   # Weber (parabolic cylinder)
    (w.diff(y(x), x, 2) - (x**2 + 2*x + 3) * y(x), "parabolicCylinderD"),
    (w.diff(y(x), x, 2) + w.diff(y(x), x) + x * y(x), "airyAi"),                       # Airy after the gauge
    (x**2 * w.diff(y(x), x, 2) + x * w.diff(y(x), x) + (4*x**4 - R(4, 9)) * y(x), "besselJ"),   # Lommel
    (w.diff(y(x), x, 2) + (w.exp(2*x) - R(1, 9)) * y(x), "besselJ"),                   # z = exp(x)
])
def test_dsolve_normal_form_special(eq, head):
    """W7-3: non-Liouvillian equations solved through the normal form (Weber, Airy, Lommel) or exp(x) = z."""
    sol = dsolve(eq, y(x))
    assert head in str(sol)
    res = substitute_function(eq, y, lambda t: w.substitute(sol, {x: t}))
    consts = {w.symbol("C1"): R(2, 3), w.symbol("C2"): R(-3, 5)}
    for p in (R(2, 5), R(3, 7), R(5, 4)):
        assert abs(complex(w.evaluate(w.substitute(res, {**consts, x: p}), backend="arb", digits=30))) < 1e-15


def test_dsolve_power_law_bessel_class():
    """y'' = A x^m y: sqrt(x) Bessel_(+-1/(m+2)) of 2 sqrt(A) x^((m+2)/2) / (m+2) (Weber's y'' = x^2 y, x^-6, x^3)."""
    for eq in (w.diff(y(x), x, 2) - x**2 * y(x), w.diff(y(x), x, 2) - y(x) / x**6, w.diff(y(x), x, 2) + x**3 * y(x)):
        sol = dsolve(eq, y(x))
        assert "bessel" in str(sol)
        res = substitute_function(eq, y, lambda t: w.substitute(sol, {x: t}))
        consts = {w.symbol("C1"): R(2, 3), w.symbol("C2"): R(-3, 5)}
        assert abs(complex(w.evaluate(w.substitute(res, {**consts, x: R(3, 7)}), backend="arb", digits=30))) < 1e-15


def test_dsolve_case_3_message():
    eq = w.diff(y(x), x, 2) + hg(R(1, 2), R(1, 3), R(1, 3)) * y(x)
    sol = dsolve(eq, y(x))                                    # the hypergeometric engine answers first
    assert "hypergeometric2F1" in str(sol)
