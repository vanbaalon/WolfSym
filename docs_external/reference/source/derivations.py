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
                        ("integrate(f, x, a, b)", "the definite integral from a to b (a, b may be -oo, oo).")],
          module="wolfsymb",
          details=["Rules: powers and polynomials; rational functions by partial fractions (logarithms and arctangents); "
                   "polynomials times exponentials, sines and cosines of linear arguments and their products (through "
                   "exponentials, results written back with cos and sin); polynomials times logarithms (by parts); "
                   "derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse "
                   "(x = x(u) for a linear-fractional u).",
                   "Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit "
                   "is not decided); Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly.",
                   "The antiderivative is differentiated and compared with f before it is used; otherwise "
                   "UnsupportedDomainError is raised."],
          setup=SETUP,
          examples={"Basic examples": ["integrate(x * sin(3*x), x)", "integrate((2*x + 3)/(x**2 + 2*x + 5), x)",
                                       "integrate(x**2 * exp(-x), x, 0, oo)"],
                    "Scope": ["integrate(sin(x)**2 * cos(x)**3, x)", "integrate(exp(-x) * cos(x), x)",
                              "integrate(diff(A(r), r) / A(r), r)", "integrate(x**2 * exp(-a*x**2), x, -oo, oo)"],
                    "Possible issues": ["# no elementary antiderivative is found: raises UnsupportedDomainError\n"
                                        "# integrate(exp(x**3), x)"]},
          related=["dsolve", "diff", "limit"], guides=G),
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
