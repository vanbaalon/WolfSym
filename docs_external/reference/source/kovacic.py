"""Reference sources: Kovacic's algorithm and the first-order classes of dsolve (core plan C7)."""
from build_reference import entry

G = ["derivations"]
SETUP = """from wolfsymb.kovacic import kovacic
from wolfsymb.odeclasses import riccati
from wolfsymb.calculus import dsolve
x = symbol("x")
y = function("y", 1)
"""

KOVACIC_CREDITS = """
- Cases 1 (a solution exp of the integral of a rational function), 2 (a quadratic extension: dihedral group) and 3
  (finite primitive group: tetrahedral, octahedral, icosahedral), the sets of exponents E_c and the recursions for
  the polynomial P: J. J. Kovacic, *An algorithm for solving second order linear homogeneous differential equations*,
  J. Symbolic Comput. 2 (1986) 3-43, [doi:10.1016/S0747-7171(86)80010-4](https://doi.org/10.1016/S0747-7171(86)80010-4).
- The construction of the solutions of case 2 from U = exp(integral of phi) and a constant, and the bounds on the
  degree of P: F. Ulmer, J.-A. Weil, *Note on Kovacic's algorithm*, J. Symbolic Comput. 22 (1996) 179-200,
  [doi:10.1006/jsco.1996.0048](https://doi.org/10.1006/jsco.1996.0048). The case structure by the possible differential
  Galois groups: M. van Hoeij, J.-A. Weil, *An algorithm for computing invariants of differential Galois groups*,
  J. Pure Appl. Algebra 117-118 (1997) 353-379,
  [doi:10.1016/S0022-4049(97)00018-5](https://doi.org/10.1016/S0022-4049(97)00018-5). The necessary conditions on the pole
  orders and the organisation of the search follow J. A. Smith, *A discussion and implementation of Kovacic's
  algorithm for ordinary differential equations*, thesis (2015).
- Case 3 written out (W7-3): Klein's theorem, every equation with a finite primitive group is a pullback of the
  standard hypergeometric equation of its group; the pullback is computed from one semi-invariant S of degree n
  (Kovacic's case-3 polynomial) and its Hessian S^2 h, h = n(n-1)(L' + L^2 - n r) - (n-1)^2 L^2 (L = S'/S, a basis of
  Wronskian 1), as f = lam (S h)^-3 (tetrahedral), lam S^2 h^3 (octahedral), lam (S h^3)^-1 (icosahedral), with lam
  from one sample point and the identity r = -Q(f) f'^2 - {f, x}/2 checked exactly: M. van Hoeij, J.-A. Weil,
  *Solving second order linear differential equations with Klein's theorem*, ISSAC 2005,
  [doi:10.1145/1073884.1073920](https://doi.org/10.1145/1073884.1073920); F. Klein, *Vorlesungen über das Ikosaeder*
  (1884) for the invariants. The solutions are (f')^(-1/2) times Riemann's P-functions in 2F1 of the standard equation.
- Number fields (W9-4): the algorithm works over any field of constants that contains the poles and the square roots it
  takes (Kovacic 1986; Ulmer-Weil 1996 above). Poles at roots of irreducible factors of degree > 1 over Q are handled
  over their splitting field K = Q(theta) (primitive element and splitting field from `numberfield`: B. M. Trager,
  *Algebraic factoring and rational function integration*, SYMSAC 1976; R. Loos, *Computing in algebraic extensions*,
  1983), extended by sqrt of a non-square leading coefficient of [sqrt r] when needed; field degree at most 16. Over K
  each solution is verified exactly in K(x) from the returned expression (its logarithmic derivative in the Riccati
  equation).
- Implementation: exact arithmetic over Q (over Q(i) when i is needed, over a number field K for algebraic poles) with own dense polynomials; the families of
  exponents are combined by a dynamic programme over the sums d (families with equal sums are merged), only d ∈ Z≥0 up to a cap
  are tried, every linear system for P is first decided modulo p = 2^61 - 1 and only passing candidates are solved over
  Q. A cut-off search (degree cap, time budget, irrational exponents) is reported as such and never as "no solution".
- The second solution after case 1 is y1 times the integral of exp(-integral of a) / y1^2 (reduction of order), kept
  as `integral(f, x)` when the integrator does not close it. Each solution is checked by the chain rule (the integral
  is a symbol W with W' = f) with the exact zero test.
"""

ODE_CREDITS = """
- Bernoulli: y' = p y + q y^n, v = y^(1-n) is linear (J. Bernoulli 1695). Homogeneous: u = y/x separates (Euler).
- Riccati: y = -u'/(q2 u) gives a second-order linear equation, solved by the second-order solvers (constant
  coefficients, Euler, Bessel and Airy, polynomial and hypergeometric solutions, Kovacic); with a known particular
  solution y = yp + 1/v is linear (Riccati 1724, Euler; E. Kamke, *Differentialgleichungen: Loesungsmethoden und
  Loesungen I*, 1977, 1.1-1.2).
- Exact equations and integrating factors mu(x), mu(y), mu(x+y), mu(x y), x^a y^b (a, b by linear algebra, checked
  exactly): E. L. Ince, *Ordinary Differential Equations* (1926) ch. 2; W. E. Boyce, R. C. DiPrima, *Elementary
  Differential Equations* sec. 2.6. Clairaut: general solution C x + f(C) and the envelope (Clairaut 1734).
- Implicit solutions F(x, y) = C1 (when y cannot be solved for) are returned as equations and checked by implicit
  differentiation.
"""

ERR = {"E_UNSUPPORTED_DOMAIN": "no Liouvillian solution (case 4, a proof), case 3 without a rational Klein pullback, a number field of the poles of degree > 16, irrational exponents, or a search cut off by its caps"}

ENTRIES = [
    entry("kovacic", [("kovacic(a, b, x)", "Liouvillian solutions of y'' + a y' + b y = 0, a and b rational functions of x over Q (poles anywhere in the algebraic closure)."),
                      ("kovacic(a, b, x, max_degree=150, cases=(1, 2, 3), budget=20.0)", "caps on the degree of the polynomial P, the cases tried and the time in seconds.")],
          module="wolfsymb.kovacic", setup=SETUP, guides=G, algorithms=KOVACIC_CREDITS, errors=ERR,
          summary="Kovacic's algorithm: a basis of Liouvillian solutions of a second-order linear ODE with rational coefficients, or a proof that there is none.",
          returns="a KovacicResult: case (1, 2, 3 or 4), basis (two expressions), group, and for case 3 the polynomial (n and omega_polynomial) satisfied by y'/y",
          trust="every solution is verified by the exact zero test (unevaluated integrals by the chain rule)",
          details=["The equation is reduced to u'' = r u with r = a²/4 + a'/2 − b. Case 1 gives solutions P ∏(x − c)^α exp(∫ rational); case 2 gives sqrt(U) exp(± (K/2) ∫ dx/U) with U algebraic (a real pair cos, sin when K² < 0); case 3 (group tetrahedral, octahedral or icosahedral: n = 4, 6, 12, the polynomial for y'/y in `omega_polynomial`) writes the solutions out as 2F1 of Klein's rational pullback z = f(x) of the standard hypergeometric equation of the group (exponent differences 1/2, 1/3 and 1/3, 1/4 or 1/5), when the poles lie in Q or Q(i): far smaller than the algebraic function of degree n (Mathematica's DSolve answers with exp(∫ Root[...])). Case 4 proves that no solution in terms of exponentials, integrals and algebraic functions exists (Airy, Weber, Bessel of non-half-integer order).",
                   "Poles at irrational algebraic numbers (roots of x² − 2, x² + x + 1, x³ − 2, ...) are handled over their splitting field; the solutions print with sqrt(…), 2^(1/3) or root(…), conjugate poles grouped (q(x)^e, or exp of the integral of the conjugate logarithmic part, which gives real atan forms).",
                   "Solutions may contain `integral(f, x)`, the unevaluated indefinite integral of reduction of order, when the integrator has no closed form.",
                   "`dsolve` calls it for the second-order linear equations that its other solvers (constant coefficients, Euler, Bessel and Airy, polynomial and hypergeometric solutions) do not recognise, and uses it in place of Bessel functions of half-integer order, which are elementary."],
          examples={"Basic examples": ["kovacic(0, -1, x).basis", "# Hermite's equation y'' - 2 x y' + 4 y = 0: the polynomial and a second solution with an integral\nkovacic(-2*x, 4, x).basis",
                                       "# Bessel of order 1/2\nkovacic(1/x, 1 - Fraction(1, 4)/x**2, x).basis"],
                    "Scope": ["# poles at ±i are handled over Q(i); the basis is real\nkovacic(0, -2/(x**2 + 1), x).basis",
                              "# poles at ±sqrt(2) with irrational exponents: computed over Q(sqrt(2))\nkovacic(0, (2*x - 1)/(x**2 - 2)**2, x).basis",
                              "# poles at the roots of x^2 + x + 1: a real atan form\nkovacic(0, 2*x/(x**2 + x + 1)**2, x).basis[0]",
                              "# Airy and Weber have no Liouvillian solutions (case 4)\n[kovacic(0, -x, x).case, kovacic(0, -x**2, x).case]",
                              "# Schwarz's list: the tetrahedral equation (exponent differences 1/2, 1/3, 1/3) is case 3\nr = kovacic(0, 3/(16*x**2) + 2/(9*(x - 1)**2) - 3/(16*x*(x - 1)), x)\n(r.case, r.group, r.n)",
                              "# case 3 written out: the octahedral equation pulled back by 4 x (1 - x); Klein's pullback found back\nq = (Fraction(3, 4)*x**4 - Fraction(3, 2)*x**3 + Fraction(223, 144)*x**2 - Fraction(115, 144)*x + Fraction(3, 16))/(x**2*(2*x - 1)**2*(x - 1)**2)\nr = kovacic(0, q, x)\n(r.group, r.detail)",
                              "dsolve(diff(y(x), x, 2) + q*y(x), y(x))"],
                    "Options": ["kovacic(0, -(1 + 2/x**2), x, cases=(1,)).basis"]},
          related=["dsolve", "riccati"]),
    entry("riccati", [("riccati(G, y, x, C, particular=None)", "the solutions of y' = G(x, y), G = q0 + q1 y + q2 y², as a list.")],
          module="wolfsymb.odeclasses", setup=SETUP, guides=G, algorithms=ODE_CREDITS,
          summary="Riccati's equation by the linearising substitution y = −u'/(q2 u), or by a known particular solution.",
          returns="a list of expressions in x and the constant C",
          details=["Without `particular` the second-order linear equation u'' − (q1 + q2'/q2) u' + q2 q0 u = 0 is solved by the second-order solvers of `dsolve` (Kovacic's algorithm among them) and y = −(u1' + C u2')/(q2 (u1 + C u2)); with `particular` (checked to satisfy the equation) y = yp + 1/v with a linear v.",
                   "`dsolve(y' − q0 − q1 y − q2 y², y)` reaches this through its first-order fallback, together with exact equations and integrating factors (μ(x), μ(y), μ(x + y), μ(x y), x^a y^b), Bernoulli equations of any exponent, homogeneous equations (implicit solutions F(x, y) = C1 as equations) and Clairaut's equation."],
          examples={"Basic examples": ["y0 = symbol('y0')\nriccati(y0**2 + 1, y0, x, symbol('C1'))", "# func: the unknown as an applied function, used in implicit answers:\nriccati(y0**2 + 1, y0, x, symbol('C1'), func=parse('y(x)'))",
                                       "dsolve(diff(y(x), x) - y(x)**2 + 2/x**2, y(x))"],
                    "Scope": ["# a known particular solution y = 1/x\ny0 = symbol('y0')\nriccati(y0**2 - 2/x**2, y0, x, symbol('C1'), particular=1/x)",
                              "# exact equation with an integrating factor, solved for y\ndsolve((3*x*y(x) + y(x)**2) + (x**2 + x*y(x))*diff(y(x), x), y(x))",
                              "# Clairaut: the general solution and the envelope\ndsolve(y(x) - x*diff(y(x), x) - diff(y(x), x)**2, y(x))",
                              "# Bernoulli with n = 3/2\ndsolve(diff(y(x), x) - 2*y(x)/x - x*y(x)**Fraction(3, 2), y(x))",
                              "# homogeneous, implicit\ndsolve(x*diff(y(x), x) - y(x)*log(y(x)/x), y(x))"],
                    "Options": ["# initial conditions fix the constant (explicit solutions; an implicit one takes one condition y(x0) = y0):\ndsolve(diff(y(x), x) - y(x)**2 - 1, y(x), (y(0), 1))"],
                    "Possible issues": ["# Only one branch of a square root is returned for separable and homogeneous equations:\ndsolve(diff(y(x), x) - (x**2 + y(x)**2)/(x*y(x)), y(x))"]},
          related=["dsolve", "kovacic"]),
]
