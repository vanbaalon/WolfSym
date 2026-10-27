"""Reference sources: trigonometric identities (wolfsymb.trig)."""

from build_reference import entry

G = ["trigonometry"]
SETUP = "x, y = symbols('x y')\n"

GUIDE = dict(
    name="trigonometry",
    title="Trigonometric identities",
    summary="""
Trigonometric and hyperbolic identities: expansion of sums and multiple angles, reduction of powers and
products to multiple angles, conversion to and from exponentials, simplification, and an exact decision
procedure for identities through exponential forms (used by equivalent and simplify). Exact values: sin, cos,
tan, sec, csc and cot at rational multiples of π with denominators 1, 2, 3, 4, 6 fold when built (L0), and the
inverse functions at those values (asin(1/2) = π/6, atan(√3) = π/3); simplify adds the nested radicals at the
denominators 5, 8, 10, 12, their inverses (atan(2 − √3) = π/12) and polygamma(1, 1/4) = π² + 8 Catalan
(`trig.exact_values`; the rules are in docs_external/semantics.md §4).
""",
    sections=[
        ("Transformations", ["trig_expand", "trig_reduce", "trig_to_exp", "exp_to_trig", "trig_simplify", "trig_factor"]),
        ("Deciding identities", ["trig_identity"]),
        ("Exact values", ["trig.exact_values", "sin", "sec", "Catalan"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, y = symbols("x y")
trig_expand(cos(3*x))                     # 4 * cos(x)^3 - 3 * cos(x)
trig_reduce(sin(x)**4)                    # cos(4 * x) / 8 - cos(2 * x) / 2 + 3/8
trig_to_exp(sin(x))                       # -1/2 * I * (exp(I * x) - exp(-I * x))
exp_to_trig(exp(I*x))                     # cos(x) + I * sin(x)
equivalent(tan(2*x), 2*tan(x)/(1 - tan(x)**2))   # True
simplify(cos(x)**4 - sin(x)**4)           # cos(2 * x)
```
""",
)

FACTOR_ALG = """- **Sum to product and Pythagorean rules:** C. Fu, W. Zhong, Z. Zeng, *Automated and readable simplification of
  trigonometric expressions*, Math. Comput. Modelling 44 (2006) 1169-1177, rules TR5, TR6 (squares), TR9, TR10 (sums
  and differences of sines and cosines), TR5-TR7 for the tangent forms; the hyperbolic table is the one obtained by
  Osborn's rule (G. Osborn, *Mnemonic for hyperbolic formulae*, Math. Gazette 2 (1902) 189).
- **Polynomial factorisation** of the sum with the trigonometric calls as atoms: the kernel's multivariate
  factorisation over Q (FLINT)."""

SHIFT_ALG = """- **Angle reduction:** the quarter-turn table sin(y + hπ/2), cos(y + hπ/2), ... is the reduction of Fu, Zhong, Zeng
  (2006); an integer multiple of π in the argument is a period or antiperiod, (-1)^n, decided from the integer facts
  of the assumption set."""

ALG = """- **Decision procedure:** every sin, cos, tan, sinh, cosh, tanh and exp of an argument that is a Q(i)-linear
  combination of monomials (x, x², log x, …) plus a constant is written through variables exp(m/L) and exp(i m/L) per
  monomial m (L clears the denominators); multiples of iπ/2 take their exact values. The difference becomes a
  rational function of the variables and the symbols; its canonical form is zero exactly when the substituted
  expression vanishes, which proves the identity (the substitution respects every operation). A nonzero form is not
  used as a refutation: `equivalent` refutes only with a witness point."""

ENTRIES = [
    entry("trig_expand", [("trig_expand(expr)", "sin, cos and tan of sums and integer multiples written through sin and cos of the atoms.")],
          details=["Mathematica: `TrigExpand`.", "Addition formulas for sums, Chebyshev recurrences for integer multiples, tan = sin/cos; "
                   "multiples of π/2 take exact values; non-integer rational multiples (x/2) stay as they are."],
          setup=SETUP,
          examples={"Basic examples": ["trig_expand(sin(2*x))", "trig_expand(cos(x + y))", "trig_expand(cos(3*x))"],
                    "Scope": ["trig_expand(sin(x + pi/2))", "trig_expand(tan(x + y))"]},
          related=["trig_reduce", "trig_simplify"], guides=G),
    entry("trig_reduce", [("trig_reduce(expr)", "products and powers of sin and cos written as sums of sin and cos of multiple angles.")],
          details=["Mathematica: `TrigReduce`.", "sin and cos are written through exp(±i a), the products multiplied out (exponentials "
                   "combine), and conjugate exponentials paired back into cos and sin (`exp_to_trig`)."],
          setup=SETUP,
          examples={"Basic examples": ["trig_reduce(sin(x)**2)", "trig_reduce(sin(x)**4)", "trig_reduce(sin(x)*cos(y))"]},
          related=["trig_expand", "exp_to_trig"], guides=G),
    entry("trig_to_exp", [("trig_to_exp(expr)", "sin, cos, tan, sec, csc, cot and their hyperbolic versions written "
                                                 "through exp.")],
          details=["Mathematica: `TrigToExp`.", "sin a = (e^{ia} − e^{−ia})/(2i), cos a = (e^{ia} + e^{−ia})/2, tan = sin/cos, "
                   "sec = 1/cos, csc = 1/sin, cot = cos/sin; sinh, cosh, tanh, sech, csch and coth with real exponents."],
          setup=SETUP,
          examples={"Basic examples": ["trig_to_exp(sin(x))", "trig_to_exp(cosh(x))", "trig_to_exp(tan(x))"]},
          related=["exp_to_trig", "trig_reduce"], guides=G),
    entry("exp_to_trig", [("exp_to_trig(expr)", "exponentials with imaginary exponents combined into cos and sin.")],
          details=["Mathematica: `ExpToTrig`. Handles purely imaginary exponents, constant phases and mixed exponents: "
                   "`exp(2 - I) + exp(2 + I)` is `2 cos(1) exp(2)` and `exp((1 + I) x)` is `exp(x) cos(x) + I exp(x) sin(x)`.",
                   "c₊ e^{iφ} + c₋ e^{−iφ} = (c₊ + c₋) cos φ + i (c₊ − c₋) sin φ, with φ oriented so that its first monomial has a "
                   "positive coefficient."],
          setup=SETUP,
          examples={"Basic examples": ["exp_to_trig(exp(I*x))", "exp_to_trig((exp(I*x) - exp(-I*x))/(2*I))",
                                       "exp_to_trig(exp(2*I*x) + exp(-2*I*x) + 3)"],
                    "Scope": ["exp_to_trig((exp(-I) + exp(I))/2)", "exp_to_trig(exp(2 - I) + exp(2 + I))", "exp_to_trig(exp((1 + I)*x))"],
                    "Properties and relations": ["# Round trip:", "exp_to_trig(trig_to_exp(sin(x)*cos(x)))"]},
          related=["trig_to_exp", "trig_reduce"], guides=G),
    entry("trig_simplify", [("trig_simplify(expr)", "the smallest of the expression, its expansion and its reduction; 0 for an identity.")],
          details=["Measured by leaf count. `simplify` calls it when its result contains trigonometric functions.",
                   "A constant function is recognised: its value at π/3, π/4 or 1/3 (when exact) is tested by "
                   "`trig_identity`, so sec(x)² − tan(x)² gives 1. sec, csc, cot and the hyperbolic reciprocals are "
                   "understood (through exponentials).",
                   "Constants in circular functions at rational multiples of π (no symbols) are evaluated exactly when "
                   "they are a rational or a rational times the square root of one: the candidate comes from a "
                   "70-digit evaluation and is accepted only after `trig_identity` proves it by cyclotomic reduction."],
          algorithms="""
- Values in the cyclotomic field Q(ζₙ); degree of cos(2π/n) is φ(n)/2: L. Watkins, Y. Zeitlin, *The minimal polynomial
  of cos(2π/n)*, Amer. Math. Monthly 100 (1993). Vanishing sums of roots of unity: J. H. Conway, A. J. Jones,
  *Trigonometric diophantine equations (On vanishing sums of roots of unity)*, Acta Arith. 30 (1976).
""",
          setup=SETUP,
          examples={"Scope": ["trig_simplify(sec(x)**2 - tan(x)**2)", "trig_simplify(cos(pi/9)*cos(2*pi/9)*cos(4*pi/9))", "trig_simplify(sin(pi/7)*sin(2*pi/7)*sin(3*pi/7))"],
                    "Basic examples": ["trig_simplify(cos(x)**4 - sin(x)**4)", "trig_simplify(2*sin(x)*cos(x))",
                                       "trig_simplify(sin(x)**2 + cos(x)**2 + sin(2*x) - 2*sin(x)*cos(x))"]},
          related=["simplify", "trig_expand", "trig_reduce"], guides=G),
    entry("trig_factor", [("trig_factor(expr)", "sums of trigonometric and hyperbolic terms written as products.")],
          details=["Mathematica: `TrigFactor`; script: `trigFactor`.",
                   "Sums of two sines, cosines, tangents, cotangents (and hyperbolic versions) become products of functions of the "
                   "half sum and half difference; `1 +- cos(x)` becomes twice a squared half angle; `sin(x)^2 - sin(y)^2` becomes "
                   "`sin(x - y) sin(x + y)`; the polynomial factorisation of the kernel splits the rest. Every step is an identity.",
                   "The result is a factored form, not always smaller: use `simplify` for the smallest form."],
          algorithms=FACTOR_ALG,
          setup=SETUP,
          examples={"Basic examples": ["trig_factor(sin(x) + sin(y))", "trig_factor(sin(x)**2 - sin(y)**2)", "trig_factor(1 - cos(x))",
                                       "trig_factor(cosh(x) - cosh(y))"],
                    "Scope": ["trig_factor(tan(x) + tan(y))", "trig_factor(sin(x) + sin(2*x) + sin(3*x))",
                              "trig_factor(x*sin(x) + x*sin(y))"],
                    "Properties and relations": ["trig_expand(trig_factor(sin(x) + sin(y)))"]},
          related=["trig_expand", "trig_reduce", "trig_simplify", "factor"], guides=G),
    entry("trig.shift_reduce", [("trig.shift_reduce(expr, facts=None)", "sin, cos, tan, cot, sec, csc with multiples of π/2 in the argument removed.")],
          module="wolfsymb.trig",
          summary="Quarter-turn and integer-multiple-of-π shifts: tan(x + π) = tan x, sin(π/2 + nπ) = (-1)^n.",
          details=["`simplify` applies it. A rational multiple of π in the argument is reduced modulo π/2; a part that is an "
                   "integer multiple of π under the integer facts gives the sign (-1)^n for sin, cos, sec, csc and nothing for tan, cot.",
                   "Without the integer fact the symbolic part is left alone. A result that would be larger is not used."],
          algorithms=SHIFT_ALG,
          setup=SETUP + "n = symbol('n')\nfrom wolfsymb.trig import shift_reduce\n",
          examples={"Basic examples": ["# facts: integer facts give the sign (-1)^n:\nshift_reduce(parse('sin(x + n*pi)'), facts=Assumptions(['element(n, integers)']))", "shift_reduce(tan(x + pi))", "shift_reduce(sin(x + pi/2))", "shift_reduce(cos(x - 3*pi/2))"],
                    "Scope": ["simplify(cos(n*pi), assumptions='element(n, Integers)')",
                              "simplify(cos(2*n*pi + x), assumptions='element(n, Integers)')"]},
          related=["simplify", "trig_expand"], guides=G),
    entry("trig.exact_values", [("trig.exact_values(expr)", "expr with the exact values of trigonometric functions at "
                                                             "rational multiples of π with denominators 5, 8, 10, 12, of "
                                                             "their inverses, and of polygamma(1, 1/4), polygamma(1, 3/4).")],
          module="wolfsymb.trig",
          summary="The simplify level of exact trigonometric values: nested radicals, inverse values and Catalan.",
          details=["Denominators 1, 2, 3, 4, 6 fold at construction (L0: sin(π/6) = 1/2, sec(π/3) = 2, asin(√2/2) = π/4, "
                   "atan(√3) = π/3). exact_values adds the nested radicals at 5, 8, 10, 12 (sin(π/5) = √(10 − 2√5)/4, "
                   "cos(π/12) = (√6 + √2)/4), the inverse functions at those values (atan(2 − √3) = π/12, "
                   "asin((√5 − 1)/4) = π/10), and polygamma(1, 1/4) = π² + 8 Catalan, polygamma(1, 3/4) = π² − 8 Catalan.",
                   "`simplify` applies it; it is not an L0 rule because nested radicals would make construction expensive "
                   "(see docs_external/semantics.md §4). Other denominators (π/7) stay symbolic."],
          setup=SETUP + "from wolfsymb.trig import exact_values\n",
          examples={"Basic examples": ["exact_values(sin(pi/5))", "exact_values(cos(pi/12) + tan(pi/8))",
                                       "exact_values(atan(2 - sqrt(3))), exact_values(asin((sqrt(5) - 1)/4))"],
                    "Scope": ["exact_values(polygamma(1, Fraction(1, 4)))", "exact_values(sec(pi/5)), exact_values(cot(pi/12))"],
                    "Properties and relations": ["# denominators 1, 2, 3, 4, 6 fold when built\nsin(pi/6), sec(pi/3), atan(sqrt(3))",
                                                 "simplify(sin(pi/12))", "sin(pi/7), exact_values(sin(pi/7))"]},
          related=["simplify", "sin", "sec", "asin", "atan", "Catalan", "polygamma"], guides=G),
    entry("trig_identity", [("trig_identity(lhs, rhs=0)", "`True` when lhs = rhs follows from the exponential forms, else `None` (undecided here).")],
          details=["The step `equivalent` uses for trigonometric expressions. `None` is not a refutation; `equivalent` refutes with a "
                   "witness point.",
                   "Constants cos(qπ), sin(qπ) become powers of z = exp(iπ/L), a primitive 2L-th root of unity: the "
                   "numerator is reduced modulo the cyclotomic polynomial Φ_2L(z) (with i = z^(L/2) and √2, √3, √5 written "
                   "through z as well), so identities between such constants are decided: cos(π/7) + cos(3π/7) + "
                   "cos(5π/7) = 1/2."],
          setup=SETUP,
          examples={"Basic examples": ["trig_identity(sin(2*x), 2*sin(x)*cos(x))", "trig_identity(cosh(x)**2 - sinh(x)**2, 1)",
                                       "trig_identity(sin(x)**2 * cos(x)**2, (1 - cos(4*x))/8)", "trig_identity(sin(x), cos(x))"],
                    "Constants": ["trig_identity(cos(pi/7) + cos(3*pi/7) + cos(5*pi/7), Fraction(1, 2))",
                                  "trig_identity(cos(pi/12), (sqrt(6) + sqrt(2))/4)"]},
          algorithms=ALG, related=["equivalent", "trig_simplify"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'trig_expand': 'trigExpand(sin(2 x))',
    'trig_reduce': 'trigReduce(sin(x)^2)',
    'trig_factor': 'trigFactor(sin(x) + sin(y))',
    'trig_simplify': 'trigSimplify(sin(x)^2 + cos(x)^2)',
    'trig_to_exp': 'trigToExp(cos(x))',
    'exp_to_trig': 'expToTrig(exp(I x))',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'trig_identity': ['trig_identity(sin(x)**2, 1 - cos(x)**2)', 'trig_identity(sin(x)**2 + cos(x)**2, rhs=1)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])
