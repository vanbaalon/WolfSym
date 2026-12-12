"""Equation solving beyond polynomials and the Lambert W function (core plan C5a)."""
from build_reference import entry

G = ["transcendental-solve"]
SETUP = "from wolfsymb import *\nfrom fractions import Fraction\nx, a = symbols('x a')"
GUIDE = dict(name="transcendental-solve", title="Transcendental and radical equations",
             summary="solve for one unknown when the equation is not polynomial: inversion of exp, log, trigonometric, hyperbolic and power heads with general integer-constant families, polynomials in f(x), Lambert W, and radicals verified exactly. The result is never wrong or silently partial.",
             sections=[("Solving", ["solve_transcendental", "TranscendentalSolutions"]),
                       ("Lambert W", ["product_log", "product_log_numeric", "product_log_derivative"])])

ERR = {"E_UNSUPPORTED_DOMAIN": "no method applies, a candidate cannot be verified, or the domain is not decided"}

GUIDE["tutorial"] = """
Use `solve_transcendental` for the equations of statistical and quantum physics that polynomial solvers cannot
touch: Wien's displacement law, a bound-state matching condition, a resonance position. The answer is exact, with
every integer constant and parameter condition stated.

```python
from wolfsymb import *
S = solve_transcendental("(x - 5)*exp(x) + 5 == 0", "x", domain="reals")
S                                                  # x = 0 and x = 5 + W_0(-5 e^-5): the Wien constant
product_log_numeric(0, -5*exp(-5), 15)            # -0.0348857682557237, so x = 5 + W_0 = 4.9651142...: h c / (lambda_max k T)
solve_transcendental("tan(x) == 1", "x")           # pi/4 + pi C1, C1 in Z
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) for the polynomial case,
[Assumptions and conditional calculation](guide-assumptions.md) for the `assumptions` option, and
[Special values](guide-special-values.md).
"""

ENTRIES = [
    entry("solve_transcendental",
          [("solve_transcendental(equation, x, domain='complexes', principal=False)", "solutions of one equation in one unknown beyond polynomials."),
           ("solve(equations, unknowns, domain=None, principal=False)", "solve dispatches here when an equation is not polynomial in its unknowns, or when domain= is given.")],
          aliases=["solve"], guides=G, setup=SETUP, errors=ERR,
          returns="TranscendentalSolutions: a sequence of {x: value} with .conditions, .constants, .complete, .messages, .at(C1=2)",
          args={"equation": "str, Expr or (lhs, rhs): 'sin(x) == 1/2'", "x": "the unknown"},
          options={"domain": dict(type="'complexes' | 'reals' | 'positives' | 'integers'", default="'complexes'",
                                  doc="where solutions are sought; 'integers' only when the solution list is finite or an integer progression, else E_UNSUPPORTED_DOMAIN"),
                   "principal": dict(type="bool", default="False",
                                     doc="no generated constants: periodic constants are 0 and Lambert W keeps k = 0. Mathematica's default Solve returns principal solutions with a message; here the default is the general family and principal=True is the subset, flagged complete == False")},
          details=["Methods, per irreducible factor of the numerator: (1) one occurrence of the unknown is isolated by inverting the outermost head (exp, log, sin, cos, tan, cot, sec, csc, sinh, cosh, tanh, their inverses, powers x^a with rational or symbolic a, a^x). Periodic inversions generate integer constants C1, C2, ... (Mathematica C[1]); a solution carrying a constant holds for every integer value of it. Complex exp uses 2 pi i C1. (2) A polynomial in u = f(x), f an exponential or circular/hyperbolic function of one argument, is solved exactly and each root inverted; roots outside the range of f are discarded (for domain='reals': |sin| <= 1, exp > 0, cosh >= 1, ... certified exactly or with Arb). (3) Lambert W: (q0 + q1 x) a^(c x + d) = r, a^(c x + d) = g x + h (a^x = b x, x + e^x = c) and x^x = r give productLog. Over the complexes the branch is a generated integer (all solutions); over the reals only the real branches k = 0 and k = -1 occur. x^x = r over the complexes returns the principal solution and says the list is partial. (4) Radicals are eliminated with a lex Groebner basis; every candidate is verified exactly in the original equation on the principal branch, so spurious roots of squaring are removed.",
                   "Parameters other than the unknown give conditions (a != 0, a > 0) in .conditions[k]; with domain='reals' they are taken as real. Conditions are never dropped. A case that no method covers (sin(x) == x/10) raises E_UNSUPPORTED_DOMAIN instead of returning a partial list."],
          examples={"Basic examples": ["solve_transcendental('sin(x) == 1/2', 'x')", "solve_transcendental('exp(2*x) - 3*exp(x) + 2 == 0', 'x', domain='reals')",
                                       "solve_transcendental('x*exp(x) == 1', 'x', domain='reals')", "solve_transcendental('2^x == 3*x', 'x', domain='reals')",
                                       "solve_transcendental('sqrt(x+1) == x-1', 'x')", "# assumptions drop the conditions they prove (compare the two):", "solve_transcendental('a*exp(x) == 1', 'x')", "solve_transcendental('a*exp(x) == 1', 'x', assumptions='a>0')", "solve_transcendental('exp(x) == -1', 'x', domain='reals')",
                                       "solve_transcendental('sin(x) == 1/2', 'x', principal=True)"]},
          related=["product_log", "solve"], trust="exact: every solution is inverted by construction or verified exactly"),
    entry("product_log", [("product_log(z)", "the principal Lambert W function W_0(z)."), ("product_log(k, z)", "the branch k.")],
          aliases=["productLog"], guides=G, setup=SETUP, errors=ERR, returns="Expr (declared function productLog)",
          details=["W_k(z) solves w exp(w) = z (Mathematica ProductLog[k, z]); productLog(z) is k = 0. Exact values: W_0(0) = 0, W_0(e) = 1, W_0(-1/e) = W_-1(-1/e) = -1, W_0(-pi/2) = i pi/2, W_0(2 log 2) = log 2. productLog is a kernel function: Mathematica's ProductLog is read as it, `diff` gives W/(z (1 + W)), `N` evaluates it with Arb (principal cut (-inf, -1/e]), and `integrate` substitutes w = W(u) for integrands in W(a + b x) or W(a x^n) (`int W(x) dx = x (W + 1/W - 1)`)."],
          examples={"Basic examples": ["product_log(1)", "product_log(-1, 2)", "product_log(0, 0)", "%ws\nproductLog(1)",
                                       "%ws\nN(productLog(1), 20)", "%ws\nintegrate(1/productLog(x)^2, x)"]},
          related=["product_log_numeric", "product_log_derivative", "solve_transcendental"]),
    entry("product_log_numeric", [("product_log_numeric(k, z=None, digits=30)", "a ball with `digits` digits for W_k(z) (Arb acb_lambertw).")],
          guides=G, setup=SETUP, errors=ERR, returns="Ball",
          details=["z is an int, Fraction, complex with rational parts or a closed exact expression."],
          examples={"Basic examples": ["product_log_numeric(0, 1)", "product_log_numeric(-1, Fraction(-1, 10), 20)", "# z as a keyword, with the number of digits:", "product_log_numeric(0, z=1, digits=40)"]},
          related=["product_log"]),
    entry("TranscendentalSolutions",
          [("solve_transcendental(equation, x)", "returns a TranscendentalSolutions: one {x: value} per solution family."),
           ("S.exact()", "the list of {unknown: value} dictionaries; S[k], len(S) and iteration give the same rows."),
           ("S.conditions[k]", "predicates under which solution k holds (parameter conditions such as a > 0)."),
           ("S.constants[k]", "the names of the integer constants (C1, C2, ...) that solution k contains; each is in Z."),
           ("S.at(C1=2)", "the rows with the named constants replaced by integers."),
           ("S.numeric(digits=30, C1=2)", "a ball for each solution, with the constants given.")],
          module="wolfsymb.transsolve", guides=G, setup=SETUP, errors=ERR,
          returns="sequence of {unknown: value}; attributes conditions, constants, complete, messages, domain, principal",
          details=["`complete` is False when the list may omit solutions (principal=True drops the periodic and Lambert W families); `messages` says what was dropped. `domain` and `principal` record the options used.",
                   "A missing constant in `numeric` or `at` leaves the symbol C1 in the value (`at`) or is an error (`numeric`)."],
          examples={"Basic examples": ["S = solve_transcendental('sin(x) == 1/2', 'x')\nS.exact(), S.constants",
                                       "S = solve_transcendental('sin(x) == 1/2', 'x')\nS.at(C1=1)",
                                       "S = solve_transcendental('a*exp(x) == 1', 'x')\nS.conditions",
                                       "S = solve_transcendental('sin(x) == 1/2', 'x', principal=True)\nS.complete, len(S)"],
                    "Constructing a result": ["# The solver builds these objects; complete, messages and domain are the fields it fills:",
                                              "S = TranscendentalSolutions('x', [{'x': parse('log(2)')}], [()], [()], complete=False, messages=['other branches omitted'], domain='reals')\nS, S.complete, S.messages, S.domain"]},
          related=["solve_transcendental", "product_log"], trust="exact"),
    entry("product_log_derivative", [("product_log_derivative(k, z)", "W_k(z) / (z (1 + W_k(z))).")],
          guides=G, setup=SETUP, errors=ERR, returns="Expr",
          details=["The derivative of the declared head productLog, as a helper (declared functions carry no kernel derivative rule)."],
          examples={"Basic examples": ["product_log_derivative(0, a)"]}, related=["product_log"]),
]
