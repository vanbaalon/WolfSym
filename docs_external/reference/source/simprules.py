"""The simplification rule database: inverse functions, abs/sign, floor/mod, piecewise (core plan C3.1)."""
from build_reference import entry

G = ["simplification-radicals-gamma"]
SETUP = "from wolfsymb import *\nfrom wolfsymb.simprules import rule_simplify\nx, y, n = symbols('x y n')"

ENTRIES = [
    entry("rule_simplify", [("rule_simplify(expr, assumptions=None)", "apply the rule database: identities with side conditions that must be proved from the assumptions.")],
          module="wolfsymb.simprules", guides=G, setup=SETUP,
          returns="expression",
          details=["The rules are data (`wolfsymb/simprules_data.py`): a left side, a right side, the side conditions and a size allowance. A rule fires only when one of its alternatives of conditions is *proved* from the assumptions (bounds that involve `pi` and `im(x)` included); an unproved condition means no rewrite, and a rule never makes the expression larger. The families are inverse functions on their principal intervals (`asin(sin x)`, `acos(cos x)`, `atan(tan x)`, `acot`, `asec`, `acsc`, `asinh(sinh x)`, `acosh(cosh x)` = `abs(x)`), `log(exp x)` for real x or `-pi < im x <= pi`, powers of powers (`(x^a)^b` for x > 0 and real a, or integer b; `(x^2)^(1/2)` = `abs(x)` for real x), arctangent sums (`atan x + atan(1/x)` = `+-pi/2` by sign, `atan x + atan y` when the result is smaller, as `atan(2) + atan(3)` = `3 pi/4`), `abs`, `sign`, `conjugate` under real, positive and negative facts, `floor`, `ceil`, `round`, `truncate`, `fractionalPart` and `mod` under integer facts, and piecewise forms of `abs`, `max`, `min` and `sign`.",
                   "`simplify` runs the rules before and after its search. Real-ness must be stated as `element(x, reals)` or by a comparison (`x > 0`, `x >= -1 && x <= 1`, or the list `['x > -1', 'x < 1']`). Neither a chained comparison `-1 < x < 1` nor `x in reals` is read by the assumption model today."],
          examples={"Basic examples": ["rule_simplify(parse('asin(sin(x))'), 'x >= -pi/2 && x <= pi/2')", "rule_simplify(parse('asin(sin(x))'))", "rule_simplify(parse('atan(x) + atan(1/x)'), 'x > 0')", "rule_simplify(parse('atan(2) + atan(3)'))"],
                    "Real facts": ["rule_simplify(parse('abs(x)^2'), 'element(x, reals)')", "rule_simplify(parse('log(exp(x))'), 'element(x, reals)')", "rule_simplify(parse('piecewise(x, y < x, y)'), 'element(x, reals) && element(y, reals)')"],
                    "Integers": ["rule_simplify(parse('floor(x + n)'), 'element(n, integers)')", "rule_simplify(parse('floor(x) + fractionalPart(x)'), 'x >= 0')"],
                    "In simplify": ["simplify(parse('asin(sin(x))'), assumptions='x > -1 && x < 1')", "simplify(parse('sqrt(x^2)'), assumptions='x > 0')"]},
          related=["simplify", "refine", "power_simplify"]),
]
