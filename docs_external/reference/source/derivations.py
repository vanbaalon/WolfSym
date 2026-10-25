"""Reference sources: integration, differential equations and variational calculus (wolfsymb.calculus)."""

from build_reference import entry

G = ["derivations"]

SETUP = """from wolfsymb import *
x, r, t, k, a, M = symbols("x r t k a M")
y = function("y", 1)
A = function("A", 1)
"""

GUIDE = dict(
    name="derivations",
    title="Integration, differential equations and variational calculus",
    summary="""
The calculus used in derivations: antiderivatives and definite integrals, ordinary differential equations
(first order: linear, separable; second order: constant coefficients, Euler-Cauchy, variation of
parameters, reduction of order), Euler-Lagrange equations of Lagrangians in unknown functions, functions
substituted into expressions with their derivatives, and power-series recurrences for linear ODEs (the
Frobenius method). Every result is checked before it is returned: integrate differentiates its
antiderivative, dsolve substitutes its solution into the equation; when the check needs (x y)^p = x^p y^p it
is made for positive variables (power_expand). Unsupported cases raise instead of guessing.
""",
    sections=[
        ("Integration", ["integrate"]),
        ("Differential equations", ["dsolve", "power_recurrence"]),
        ("Variational calculus and functions", ["euler_lagrange", "substitute_function", "power_expand"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, k = symbols("x k"); y = function("y", 1)
integrate(x**2 * exp(-x), x, 0, oo)                  # 2
dsolve(diff(y(x), x, 2) + k**2 * y(x), y(x))          # C1 cos(k x) + C2 sin(k x)
euler_lagrange(diff(y(x), x)**2/2 - k*y(x)**2/2, y(x))   # -k y - y''
```
""",
)

ENTRIES = [
    entry("integrate", [("integrate(f, x)", "an antiderivative of f in x (no constant)."),
                        ("integrate(f, x, a, b)", "the definite integral from a to b (a, b may be -oo, oo)."),
                        ("integrate(f, x, a, b, assume=\"a > b > u > c\")", "a definite integral with parameters, valid in the stated region."),
                        ("integrate(f, x, a, b, backend=\"arb\", digits=30)", "the numerical value as a certified `Ball`.")],
          module="wolfsymb",
          summary="Antiderivative or definite integral of f in x, every result checked.",
          returns="An expression. Without `assume`, a definite integral whose value depends on the region of its "
                  "parameters is `piecewise(value, region, integral(f, x, a, b))`; a result valid under a convergence "
                  "condition is `piecewise(value, condition, divergent())`.",
          conventions=["elliptic integrals in Mathematica's parameter m = k^2 (ellipticF(phi, m))",
                       "principal branches; an antiderivative holds on the interval around the sample point it was "
                       "built at (between singularities and branch points of the integrand)"],
          errors={"E_UNSUPPORTED_DOMAIN": "no antiderivative found, or a result that disagrees with the numerical integral",
                  "E_BUDGET_TIME": "a time budget ran out"},
          trust="every antiderivative is differentiated or compared with certified quadrature; every definite result "
                "is compared with the numerical integral at sample values",
          details=["Rules: powers and polynomials; rational functions by partial fractions (logarithms and arctangents); "
                   "polynomials times exponentials, sines and cosines of linear arguments and their products (through "
                   "exponentials, results written back with cos and sin); polynomials times logarithms (by parts); "
                   "derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse "
                   "(x = x(u) for a linear-fractional u).",
                   "Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit "
                   "is not decided); Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly.",
                   "The antiderivative is differentiated and compared with f before it is used; otherwise "
                   "UnsupportedDomainError is raised.",
                   "Algebraic integrands R(x, √P), deg P ≤ 4, and algebraic functions of sin and cos go through "
                   "`algint` (elliptic integrals in Legendre form: ∫dx/√(1 − k² sin²x) = F(x|k²)); definite integrals of "
                   "R(x)/√(cubic or quartic) through Carlson's reduction (`elliptic.definite`); see the integration guide."],
          setup=SETUP,
          examples={"Basic examples": ["integrate(x * sin(3*x), x)", "integrate((2*x + 3)/(x**2 + 2*x + 5), x)",
                                       "integrate(x**2 * exp(-x), x, 0, oo)"],
                    "Scope": ["integrate(sin(x)**2 * cos(x)**3, x)", "integrate(exp(-x) * cos(x), x)",
                              "integrate(diff(A(r), r) / A(r), r)", "integrate(x**2 * exp(-a*x**2), x, -oo, oo)"],
                    "Options": ["integrate(1/sqrt((3 - x)*(2 - x)*(x - 1)), x, 1, Fraction(3, 2))",
                                "integrate(besselK(0, x), x, 0, oo, backend='arb', digits=20)"],
                    "Applications": ["k = symbol('k')\nintegrate(1/sqrt(1 - k**2*sin(x)**2), x)",
                                     "integrate(sqrt(x**2 + x + 1), x)"],
                    "Possible issues": ["# no elementary antiderivative is found: raises UnsupportedDomainError\n"
                                        "# integrate(exp(x**3), x)"]},
          related=["dsolve", "diff", "limit", "integration.integrate_numeric", "elliptic.definite"], guides=G + ["integration"]),
    entry("dsolve", [("dsolve(eq, y(x))", "the general solution of an ordinary differential equation (eq is an expression = 0 or a pair (lhs, rhs)).")],
          module="wolfsymb",
          details=["First order: y' = G(x) (integration), linear (integrating factor), separable; the implicit relation is "
                   "solved for y when it is polynomial in y (factors of degree ≤ 2), a power of a function of y, or a "
                   "combination of logarithms (the constant becomes multiplicative).",
                   "Second order: y missing (a first-order equation for y'), linear with constant coefficients or of "
                   "Euler-Cauchy type (complex roots give real cos/sin forms, double roots x or log x factors), with a "
                   "right-hand side by variation of parameters.",
                   "Integration constants are C1, C2, … (names already in the equation are skipped). Several branches "
                   "are returned as a list. Each solution is substituted into the equation and checked."],
          setup=SETUP,
          examples={"Basic examples": ["dsolve(diff(y(x), x) - y(x), y(x))", "dsolve(diff(y(x), x, 2) + k**2*y(x), y(x))"],
                    "Scope": ["# Schwarzschild's G_tt = 0 is separable:\ndsolve(diff(y(r), r) - y(r)*(1 - y(r))/r, y(r))",
                              "dsolve(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + y(x), y(x))",
                              "# resonance: the particular solution grows like x sin(x)\ndsolve(diff(y(x), x, 2) + y(x) - cos(x), y(x))",
                              "dsolve(diff(y(t), t) - sqrt(k/y(t)), y(t))"]},
          related=["integrate", "power_recurrence", "substitute_function"], guides=G),
    entry("power_recurrence", [("power_recurrence(eq, y(x))", "{j: c_j(m)} with L[x^m] = Σ_j c_j(m) x^(m+j) for the linear operator L of the equation.")],
          module="wolfsymb",
          details=["For a linear ODE with Laurent-polynomial coefficients. For y = Σ a_k x^(k+s), the lowest shift gives the "
                   "indicial equation c_jmin(s) = 0, and two shifts give a two-term recurrence for the coefficients "
                   "(the Frobenius method); a recurrence that must terminate gives quantisation conditions."],
          setup=SETUP,
          examples={"Basic examples": ["# Hermite's equation: c_(k+2)/c_k = 2(k - n)/((k+1)(k+2))\n"
                                       "power_recurrence(diff(y(x), x, 2) - 2*x*diff(y(x), x) + 2*k*y(x), y(x))"],
                    "Applications": ["# Bessel's equation of order k: indicial equation m^2 = k^2\n"
                                     "power_recurrence(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + (x**2 - k**2)*y(x), y(x))"]},
          related=["dsolve", "series"], guides=G),
    entry("euler_lagrange", [("euler_lagrange(L, u(x))", "the Euler-Lagrange expression E_u = Σ (−D)^α ∂L/∂u_α (the field equation is E_u = 0)."),
                             ("euler_lagrange(L, [u(x, y), v(x, y)])", "a list, one per field (several independent variables are allowed).")],
          module="wolfsymb",
          details=["Every derivative of the field occurring in L is a jet variable; total derivatives are taken with the chain "
                   "rule. Used for reduced actions (Weyl's method), geodesics and field theories."],
          setup=SETUP,
          examples={"Basic examples": ["euler_lagrange(diff(y(t), t)**2/2 - k*y(t)**2/2, y(t))"],
                    "Applications": ["# geodesics of the flat plane in polar coordinates\n"
                                     "R, P = function('R', 1), function('P', 1)\n"
                                     "euler_lagrange(diff(R(t), t)**2 + R(t)**2*diff(P(t), t)**2, [R(t), P(t)])"]},
          related=["substitute_function", "dsolve"], guides=G),
    entry("substitute_function", [("substitute_function(e, y(x), g)", "e with the function y replaced by g (an expression in x, or a Python callable), derivatives included.")],
          module="wolfsymb",
          details=["`replace` only replaces the subtree y(x); substitute_function also replaces diff[x](y(x)) and higher "
                   "derivatives by the derivatives of g."],
          setup=SETUP,
          examples={"Basic examples": ["substitute_function(A(r)**2 * diff(A(r), r, 2), A(r), 1 - 2*M/r)",
                                       "substitute_function(diff(y(x), x) + y(x), y(x), lambda s: exp(-s))"]},
          related=["replace", "dsolve"], guides=G),
    entry("power_expand", [("power_expand(e)", "(x y)^p → x^p y^p, (x^a)^p → x^(a p), log(x y) → log x + log y: identities valid for positive quantities.")],
          module="wolfsymb",
          details=["Like Mathematica's PowerExpand. It is not applied automatically (the identities fail for negative "
                   "or complex values); integrate and dsolve use it only as a last resort when checking their results, "
                   "which then holds for positive variables."],
          setup=SETUP,
          examples={"Basic examples": ["power_expand(sqrt(x**2 * k))", "power_expand(log(x * k**2))"]},
          related=["simplify", "dsolve"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'integrate': 'integrate[x : 0 .. 1](x^2)\nintegrate(x exp(x), x)\nintegrate(1/(1 + x^2), x, 0, 1)',
    'dsolve': 'dsolve(diff[x](y(x)) - y(x), y(x))\ndsolve(diff[x, x](y(x)) + y(x), y(x))',
    'power_expand': 'powerExpand(sqrt(x^2))',
    'euler_lagrange': 'eulerLagrange(diff[t](y(t))^2/2 - k y(t)^2/2, y(t))',
    'power_recurrence': 'powerRecurrence(diff[x, x](y(x)) - 2 x diff[x](y(x)) + 2 k y(x), y(x))',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'euler_lagrange': ["X, Y = symbols('X Y')\nuf = function('uf', 2)\neuler_lagrange(diff(uf(X, Y), X)**2 + diff(uf(X, Y), Y)**2, uf(X, Y), variables=[X, Y])"],
    'integrate': ["a, b, c, u = symbols('a b c u')\nintegrate(1/sqrt((a - x)*(b - x)*(x - c)), x, c, u, assume='a > b > u > c')"],
    'power_recurrence': ['power_recurrence(diff(y(x), x, 2) + y(x), y(x), m=k)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])
