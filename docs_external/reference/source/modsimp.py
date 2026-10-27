"""Simplification modulo equations and zero recognition (core plan C3.2, C3.3)."""
from build_reference import entry

G = ["simplification-modulo-zero"]
SETUP = "from wolfsymb import *\nfrom wolfsymb.modsimp import simplify_modulo\nfrom wolfsymb.zerotest import is_zero, zero_test\nx, y, a = symbols('x y a')"
GUIDE = dict(name="simplification-modulo-zero", title="Simplification modulo equations and zero recognition",
             summary="simplify_modulo reduces an expression by the Groebner basis of equation assumptions (trigonometric and exponential atoms become polynomial variables); is_zero and the script functions isZero and equivalent decide whether a constant or expression is zero by an exact ladder and never answer True from numerics alone.",
             sections=[("Modulo equations", ["simplify_modulo"]), ("Zero recognition", ["is_zero"])])
GUIDE["tutorial"] = """
Equations such as `cos(x) = 1/2` or `a^2 = a + 1` generate an ideal; `simplify_modulo` reduces the target by its
Groebner basis and returns the smallest normal form among several elimination orders. `simplify(expr, modulo=eqs)`
does the same after the ordinary search.

```python
from wolfsymb import *
from wolfsymb.modsimp import simplify_modulo
simplify_modulo(parse("sin(x)^2"), ["cos(x) == 1/2"])      # 3/4
simplify_modulo(parse("a^3"), ["a^2 == a + 1"])            # 2 a + 1
```

`is_zero` and `equivalent` return True, False or unknown (None; `Unknown` in scripts). True is always a proof.
"""

ENTRIES = [
    entry("simplify_modulo", [("simplify_modulo(expr, equations, variables=None, seconds=30.0)", "simplify an expression modulo polynomial, trigonometric and exponential equations.")],
          module="wolfsymb.modsimp", aliases=["simplifyModulo"], guides=G, setup=SETUP,
          returns="expression",
          details=["The equations (strings `\"lhs == rhs\"`, `eq(lhs, rhs)` expressions, `Equation` objects, pairs, or expressions meaning `expr = 0`) generate an ideal in the polynomial ring whose variables are the symbols and the non-polynomial atoms: `sin(t)` and `cos(t)` become variables with `s^2 + c^2 = 1` (hyperbolic functions with `c^2 - s^2 = 1`), `exp(t)` and `exp(-t)` become `u` and `w` with `u w = 1`, `p/q` powers of positive rationals become `r^q = b^p`, and multiple angles are expanded first. Numerator and denominator are reduced by a Groebner basis (F4) in lex orders with each target variable last and in degrevlex; a denominator that does not reduce to a constant is inverted in the quotient ring when possible.",
                   "The smallest leaf count among the input, the normal forms of all orders, and their factored and collected variants wins, ties going to the input, so the result is never larger than the input: `x^2 + y` modulo `x^2 + y^2 = 1` stays, `x^4 + x^2 + x` modulo `x^3 = 1` is `x (x + 2)`. For two or three symbols the products of pairs are also tried as extra variables (`x^3 + y^3` modulo `x + y = 3` is `27 - 9 x y`). An equation linear in a symbol that occurs in function arguments (`b = 2 a`) is solved and substituted first, so `sin(b) - 2 sin(a) cos(a)` modulo `b = 2 a` is 0. `variables=[...]` forces those variables last in a single lex order and returns that normal form as is. Inconsistent equations raise ValueError; `seconds` is a cooperative time budget after which the input is returned.",
                   "Through `simplify(expr, modulo=eqs)` the result of the ordinary search is reduced. Equation assumptions given as `assumptions=` strings are not supported (the assumption parser accepts predicates only)."],
          examples={"Basic examples": ["simplify_modulo(parse('sin(x)^2'), ['cos(x) == 1/2'])", "simplify_modulo(parse('x^4 + x^2 + x'), ['x^3 == 1'])", "simplify_modulo(parse('a^3'), ['a^2 == a + 1'])", "%ws\nsimplifyModulo(sin(x)^2, {cos(x) = 1/2})", "# seconds: a cooperative time budget, after which the input is returned:\nsimplify_modulo(parse('x^5'), ['x^2 == x + 1'], seconds=5)"],
                    "Rational functions": ["simplify_modulo(parse('(a + 2)/(a^2 + 1)'), ['a^2 == a + 1'])", "simplify_modulo(parse('x^3 + y^3'), ['x + y == 3'])", "simplify_modulo(parse('sin(b) - 2*sin(a)*cos(a)'), ['b == 2*a'])", "simplify_modulo(parse('(x^2 + y)/(x^2 - y)'), ['x^2 + y^2 == 1'])"],
                    "Trigonometric and exponential": ["simplify_modulo(parse('cos(2*x)'), ['sin(x) == 1/3'])", "simplify_modulo(parse('exp(2*x) + exp(-x)'), ['exp(x) == 2'])", "simplify_modulo(parse('x^2 + y'), ['x^2 + y^2 == 1'], variables=[x])", "simplify(parse('sin(x)^2'), modulo='cos(x) == 1/2')"]},
          related=["simplify", "groebner_basis", "polynomial_reduce"]),
    entry("is_zero", [("is_zero(expr, seconds=20.0)", "True, False or None for expr == 0 by an exact ladder."),
                      ("zero_test(expr, seconds=20.0)", "(value, rung) with the step that decided.")],
          module="wolfsymb.zerotest", aliases=["isZero", "equivalent"], guides=G, setup=SETUP,
          returns="True, False or None (script: true, false or Unknown)",
          details=["The ladder: structure and rational canonical form, the exponential form of trigonometric functions, exact algebraic numbers (nested radicals and `root` objects), Calcium (`ca_t`) for constants built from rationals, i, pi, exp, log, trigonometric functions, Gamma, radicals and algebraic numbers, and finally an Arb enclosure that can only prove non-zero. A ball containing zero gives None, never True. In scripts `isZero(e)` and `equivalent(a, b)` use the same ladder (the Python `equivalent` in `wolfsymb.api` is the older entry with witnesses).",
                   "`zerotest.equivalent(a, b)` is `is_zero(a - b)`."],
          examples={"Basic examples": ["is_zero(parse('log(2) + log(3) - log(6)'))", "is_zero(parse('exp(I*pi) + 1'))", "is_zero(parse('sqrt(2) + sqrt(3) - sqrt(5 + 2*sqrt(6))'))", "%ws\nisZero(log(2) + log(3) - log(6))", "# seconds: after the budget the answer is None (unknown):\nis_zero(parse('pi - 355/113'), seconds=5)"],
                    "Certified non-zero": ["is_zero(parse('pi - 355/113'))", "is_zero(parse('exp(pi*sqrt(163)) - 640320^3 - 744'))", "zero_test(parse('log(sqrt(2)+1) + log(sqrt(2)-1)'))"],
                    "Unknown": ["is_zero(parse('x + y'))"]},
          related=["simplify_modulo", "root_reduce", "simplify"]),
]
