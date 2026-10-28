"""Reference sources: recurrence solving and generating functions (core plan C7)."""
from build_reference import entry

G = ["recurrences"]
SETUP = "n, x, a = symbols('n x a')\nf = function('f', 1)\n"

GUIDE = dict(name="recurrences", title="Recurrences and generating functions",
             summary="Closed forms of linear recurrences with constant and polynomial coefficients (characteristic roots, hypergeometric and d'Alembertian solutions, undetermined coefficients, variation of constants), first-order sums and products, simple nonlinear recurrences and rational generating functions. Every closed form is checked against the recurrence before it is returned.",
             sections=[("Solving", ["rsolve"]),
                       ("Generating functions", ["generating_function", "series_coefficient"])])

ERR = {"E_UNSUPPORTED_DOMAIN": "the recurrence is outside the supported classes, or the solutions found do not span the solution space",
       "E_UNDEFINED": "the initial values contradict the recurrence",
       "E_USAGE": "the arguments are not a recurrence for the given function"}

GUIDE["tutorial"] = """
Recurrences appear as the discrete form of equations of motion and as relations among integrals: a transfer-matrix
recursion, the coefficients of a Frobenius series, an integration-by-parts reduction in n. `rsolve` returns the
closed form that a physicist would otherwise guess and verify.

```python
from wolfsymb import *
n = symbol("n")
f = function("f", 1)
rsolve([f(n + 2) - 4*f(n + 1) + 3*f(n), f(0) - 1, f(1) - 2], f(n), n)   # (3^n + 1)/2
rsolve([f(n + 1) - (n + 1)*f(n), f(0) - 1], f(n), n)                    # n!
```

See also: [Calculus, series, limits and numerics](guide-calculus.md) for the series whose coefficients these are,
and [Integers and number theory](guide-number-theory.md).
"""

ENTRIES = [
    entry("rsolve", [("rsolve(eqs, f(n), n, partial=False)", "the closed form of f(n) for a recurrence and optional initial values f(k) = v (Mathematica's RSolve).")],
          setup=SETUP, guides=G, aliases=["rsolve", "RSolve"], errors=ERR,
          returns="expression in n (with constants C1, C2, ... when initial values are missing), or a PartialSolution with partial=True",
          details=["`eqs` is one equation or a list holding one recurrence and initial values. An equation is an `Equation` (script `a = b`), a pair `(lhs, rhs)` or an expression equal to zero. The unknown is given as `f(n)` or as `f` with the variable `n`; the recurrence relates f(n + k) for integer shifts k.",
                   "Linear, constant coefficients: the characteristic polynomial is factored over Q and solved with `roots` (radicals, or `root` objects for higher irreducible factors). A root of multiplicity m contributes n^k r^n, k < m. Complex-conjugate roots with an argument that is a rational multiple of pi give rho^n cos(theta n) and rho^n sin(theta n); other complex roots stay as exponentials. A right-hand side that is a sum of polynomial * exponential * sin/cos terms in n is solved by undetermined coefficients (also at resonance); any other right-hand side by variation of constants, with the sum evaluated by `sum` closed forms. A zero characteristic root is not supported.",
                   "Linear, polynomial coefficients: hypergeometric solutions by Petkovsek's Hyper; when they do not span the solution space the order is reduced and the sums of the lower-order solutions are evaluated in closed form (d'Alembertian solutions: derangement numbers are n! times a partial sum of exp(-1)). Rational and hypergeometric right-hand sides use Abramov's algorithm, others variation of constants. First order: f(n + 1) = a(n) f(n) + b(n) is a product and a sum, with symbolic constants allowed.",
                   "Nonlinear: f(n + 1) = c f(n)^k (k rational, k not 0 or 1) and f(n + 1) = (a f(n) + b)/(c f(n) + d) with constant coefficients (Riccati, linearised). The power-law constant is taken positive when f(0) is not given.",
                   "A general solution is returned only when the solutions found span the solution space. Otherwise `rsolve` raises E_UNSUPPORTED_DOMAIN naming what was found; with `partial=True` it returns a `PartialSolution` (`solutions`, `particular`, `order`, `complete = False`), never presented as the general solution. Contradictory initial values raise E_UNDEFINED. Every solution is substituted into the recurrence and compared at n = 0..29 with exact values before it is returned (a basis term n^k r^n of constant coefficients is instead proved exactly: r is a root of the characteristic polynomial and of its first k derivatives); with fewer initial values than the order the remaining constants are C1, C2, ... (names already present are skipped)."],
          examples={"Basic examples": ["rsolve([f(n + 2) - f(n + 1) - f(n), f(0), f(1) - 1], f(n), n)",
                                       "rsolve((f(n + 2), f(n + 1) + f(n)), f(n), n)",
                                       "rsolve([(f(n + 1), (n + 1) * f(n)), (f(0), 1)], f(n), n)",
                                       "%ws\nrsolve({f(n+2) = f(n+1) + f(n), f(0) = 0, f(1) = 1}, f(n), n)"],
                    "Scope": ["# Double roots give n r^n, complex roots trigonometric forms.\nrsolve([(f(n + 2), 4*f(n + 1) - 4*f(n)), (f(0), 0), (f(1), 2)], f(n), n)",
                              "rsolve([(f(n + 2), f(n + 1) - f(n)), (f(0), 0), (f(1), 1)], f(n), n)",
                              "# Inhomogeneous terms 2^n, n^2 and trigonometric terms.\nrsolve([(f(n + 1), 3*f(n) + 2**n), (f(0), 1)], f(n), n)",
                              "rsolve([(f(n + 1), f(n) + n**2), (f(0), 0)], f(n), n)",
                              "# Catalan numbers: a hypergeometric solution.\nrsolve([(f(n + 1), 2*(2*n + 1)/(n + 2) * f(n)), (f(0), 1)], f(n), n)",
                              "# Derangements: d'Alembertian (n! and a sum).\nrsolve([(f(n + 2), (n + 1)*(f(n + 1) + f(n))), (f(0), 1), (f(1), 0)], f(n), n)",
                              "rsolve([(f(n + 3), 2*f(n + 2) + 2*f(n + 1) - 4*f(n)), (f(0), 1), (f(1), 0), (f(2), 3)], f(n), n)",
                              "rsolve([(f(n + 1), f(n)**2), (f(0), 3)], f(n), n)",
                              "rsolve([(f(n + 1) * (f(n) + 1), 2*f(n) + 1), (f(0), 1)], f(n), n)"],
                    "Possible issues": ["# No hypergeometric or d'Alembertian solution: a coded error, or the partial result.\nrsolve((f(n + 2), n*f(n + 1) + f(n)), f(n), n, partial=True)"]},
          related=["generating_function", "series_coefficient", "dsolve"]),
    entry("generating_function", [("generating_function(a, n, x)", "the sum of a(n) x^n over n >= 0 in closed form.")],
          setup=SETUP, guides=G, aliases=["generatingFunction", "GeneratingFunction"], errors=ERR,
          returns="expression in x",
          details=["Polynomial * exponential * trigonometric terms in n are summed through (x d/dx)^k 1/(1 - y); other terms (hypergeometric) go through the closed forms of `sum`. The result is the value where the series converges; a divergent series raises E_UNSUPPORTED_DOMAIN."],
          examples={"Basic examples": ["generating_function(2**n, n, x)", "generating_function(n**2, n, x)",
                                       "generating_function(1/gamma(n + 1), n, x)", "%ws\ngeneratingFunction(3^n n, n, x)"]},
          related=["series_coefficient", "rsolve"]),
    entry("series_coefficient", [("series_coefficient(gf, x, n)", "the coefficient of x^n in a rational function of x, in closed form.")],
          setup=SETUP, guides=G, aliases=["seriesCoefficient"], errors=ERR,
          returns="expression in n",
          details=["The denominator gives a linear recurrence, solved with `rsolve` from the first coefficients. Requires rational coefficients, a regular point at x = 0 and degree(numerator) < degree(denominator); other cases raise E_UNSUPPORTED_DOMAIN."],
          examples={"Basic examples": ["series_coefficient(1/(1 - x - x**2), x, n)", "series_coefficient(1/(1 - x)**3, x, n)",
                                       "%ws\nseriesCoefficient(1/(1 - 3 x + 2 x^2), {x, 0, n})"]},
          related=["generating_function", "rsolve"]),
]
