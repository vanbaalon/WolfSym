"""Merging powers with equal exponents and logarithms (core plan C3, canonical radicals and powers)."""
from build_reference import entry

G = ["simplification-radicals-gamma"]
SETUP = "from wolfsymb import *\nx, y, n = symbols('x y n')"

ENTRIES = [
    entry("power_simplify", [("power_simplify(expr, assumptions=None, powers=True, logs=True)", "merge a^n b^n into (a b)^n and sums of logarithms when the bases are positive.")],
          module="wolfsymb.powsimp", aliases=["powerSimplify"], guides=G, setup=SETUP,
          returns="expression",
          details=["Factors with the same exponent are merged when their bases are positive: positive constants (checked by certified numerical evaluation, so `1 + sqrt(5)` and `1/2` count) or symbols proved positive by `assumptions`. One base of a group may be arbitrary, because `a^n b^n = (a b)^n` holds for every complex `b` and exponent `n` when `a > 0`. A merge is kept only when its leaf count does not exceed that of the factors it replaces, and it is skipped when the kernel would split the power again.",
                   "Sums of logarithms of positive rationals are reduced through the prime factorisation of the arguments, so `log(2) + log(3) - log(6)` is 0 and `log(6) - log(2)` is `log(3)`; the smallest of the single-logarithm form, the prime form and the form with a common rational factor is kept. `log(a) + log(b) - log(c)` becomes `log(a b / c)` for positive a, b, c.",
                   "`simplify` runs this pass on its result (option `powsimp=False` turns it off). Products of numeric radicals with equal exponents are merged by the kernel itself at construction, as Mathematica does: `sqrt(2) sqrt(3) = sqrt(6)`, `2^(1/3) 3^(1/3) = 6^(1/3)`, `sqrt(6) sqrt(10) = 2 sqrt(15)`; powers with different exponents (`sqrt(2) 3^(1/3)`) and negative bases are not merged."],
          examples={"Basic examples": ["power_simplify(parse('(1/2)^n*(1 + sqrt(5))^n'))", "power_simplify(parse('log(2) + log(3) - log(6)'))", "power_simplify(parse('log(6) - log(2)'))", "%ws\npowerSimplify(log(2) + log(3))"],
                    "Under assumptions": ["power_simplify(parse('sqrt(x)*sqrt(y)'))", "power_simplify(parse('sqrt(x)*sqrt(y)'), ['x > 0', 'y > 0'])", "power_simplify(parse('log(x) + log(y)'), assumptions=['x > 0', 'y > 0'])"],
                    "Switching one family off": ["power_simplify(parse('(1/2)^n*(1 + sqrt(5))^n + log(2) + log(3)'), logs=False)", "power_simplify(parse('(1/2)^n*(1 + sqrt(5))^n + log(2) + log(3)'), powers=False)"],
                    "In simplify": ["simplify(parse('(1/2)^n*(1 + sqrt(5))^n'))", "simplify(parse('(1/2)^n*(1 + sqrt(5))^n'), powsimp=False)", "parse('sqrt(2)*sqrt(3)*sqrt(5)')", "parse('2^(1/3)*3^(1/3)')"]},
          related=["simplify", "denest_radicals", "gamma_simplify"]),
]
