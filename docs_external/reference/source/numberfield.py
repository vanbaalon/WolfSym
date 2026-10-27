"""Number fields and factoring over algebraic extensions (core plan C1c)."""
from build_reference import entry

G = ["number-fields"]
SETUP = "from wolfsymb import *\nfrom wolfsymb.numberfield import *\nx, y = symbols('x y')"
NF_CREDITS = """
- Factorisation: B. M. Trager, *Algebraic factoring and rational function integration*, Proc. SYMSAC 1976 (square-free
  shift, norm by a resultant, factorisation over Q, gcd over K). The gcd in K[x] and the element arithmetic run on FLINT's
  `nf_elem` (the former Antic library). Multivariate polynomials use the same shift on the first variable with a
  recursive primitive-remainder gcd over K.
- Primitive element: R. Loos, *Computing in algebraic extensions*, in Computer Algebra (Springer, 1983): theta = a + c b with
  a small integer c, accepted when gcd(m_a(theta - c y), m_b(y)) over Q(theta) is linear. Every result is checked with
  FLINT `qqbar`.
- Not used (follow-ups): modular gcd over number fields, A. Encarnacion, *Computing GCDs of polynomials over algebraic
  number fields*, J. Symbolic Comput. 20 (1995), and the relative van Hoeij factorisation, K. Belabas, *A relative van
  Hoeij algorithm over number fields*, J. Symbolic Comput. 37 (2004). No code from PARI, Singular or Sage was used.
"""
GUIDE = dict(name="number-fields", title="Number fields and factoring over extensions",
             summary="Factor a polynomial over Q(a) or Q(a, b, ...) for algebraic numbers a, b (radicals, I, root objects), find a primitive element, work with elements of a number field and compute splitting fields of small degree.",
             sections=[("Factoring", ["factor_over"]), ("Fields and elements", ["primitive_element", "number_field", "splitting_field"])])
GUIDE["tutorial"] = """
```python
from wolfsymb import *
from wolfsymb.numberfield import *
x = symbol("x")
factor(x**4 + 1, extension=parse("sqrt(2)"))          # (x^2 - sqrt(2) x + 1)(x^2 + sqrt(2) x + 1)
factor_over(parse("x^4 - 10*x^2 + 1"), [parse("sqrt(2)"), parse("sqrt(3)")])   # four linear factors
```

In scripts: `factor(x^4 + 1, extension -> sqrt(2))`, `primitiveElement(sqrt(2), sqrt(3))`, `splittingField(x^3 - 2)`.
"""

ENTRIES = [
    entry("factor_over", [("factor_over(p, extension=None, variables=None)", "factor a polynomial over Q(extension), univariate or multivariate.")],
          module="wolfsymb.numberfield", aliases=["factor(p, extension -> a)"], guides=G, setup=SETUP, returns="expression",
          details=["`extension` is an algebraic number (rational powers, I, `root` objects), a list of them, a `NumberField`, or `'automatic'` (the algebraic numbers in the coefficients). Also available as the `extension=` option of `factor` and `Extension -> a` in scripts. The factors are irreducible over the field, with content cleared in the generators and a rational constant in front; every result was checked against Mathematica's `Factor[p, Extension -> a]` (degrees of the irreducible factors) in tests/unit/test_numberfield.py.",
                   "The field Q(a) is represented by a primitive element, so several generators cost one field of the product degree; fields of degree above 12 get slow."],
          examples={"Basic examples": ["factor_over(parse('x^4 + 1'), parse('sqrt(2)'))", "factor_over(parse('x^4 + 1'), parse('I'))", "factor(parse('x^4 + 1'), extension=parse('sqrt(-2)'))", "%ws\nfactor(x^4 + 1, extension -> sqrt(2))"],
                    "Several generators and cube roots": ["factor_over(parse('x^4 - 10*x^2 + 1'), [parse('sqrt(2)'), parse('sqrt(3)')])", "factor_over(parse('x^3 - 2'), parse('2^(1/3)'))", "factor_over(parse('x^6 - 2'), [parse('2^(1/3)'), parse('sqrt(-3)')])"],
                    "Several variables": ["factor_over(parse('x^2 - 2*y^2'), parse('sqrt(2)'))", "factor_over(parse('x^4 + y^4'), [parse('sqrt(2)'), parse('I')])"],
                    "Options": ["# variables: the polynomial variables; field: an existing NumberField instead of extension:",
                                "factor_over(parse('x^2 - 2*y^2'), parse('sqrt(2)'), variables=[parse('x'), parse('y')])",
                                "factor_over(parse('x^4 + 1'), field=number_field(parse('sqrt(2)')))"]},
          algorithms=NF_CREDITS, related=["factor", "primitive_element", "minimal_polynomial"]),
    entry("primitive_element", [("primitive_element(generators)", "a primitive element of Q(a1, a2, ...) with each ai as a polynomial in it.")],
          module="wolfsymb.numberfield", aliases=["primitiveElement"], guides=G, setup=SETUP, returns="PrimitiveElement (theta, minimal_polynomial, expressions)",
          details=["theta = a1 + c2 a2 + ..., with small integers ci; `expressions` gives each ai as a polynomial in x standing for theta, checked exactly with qqbar."],
          examples={"Basic examples": ["pe = primitive_element([parse('sqrt(2)'), parse('sqrt(3)')])\n(pe.theta, pe.minimal_polynomial, pe.expressions)", "%ws\nprimitiveElement(sqrt(2), sqrt(3))"]},
          algorithms=NF_CREDITS, related=["number_field", "minimal_polynomial"]),
    entry("number_field", [("number_field(alpha)", "the field Q(alpha) with element arithmetic.")],
          module="wolfsymb.numberfield", aliases=["numberField"], guides=G, setup=SETUP, returns="NumberField",
          details=["Attributes: `degree`, `theta`, `minimal_polynomial()`, `generators`. `K.element(expr)` gives an element supporting `+ - * / **`, `inverse()`, `to_expr()`, `embedding()` (the exact qqbar value) and `minimal_polynomial()`."],
          examples={"Basic examples": ["K = number_field([parse('sqrt(2)'), parse('sqrt(3)')])\n(K.degree, K.minimal_polynomial())", "K = number_field(parse('sqrt(2)'))\na = K.element(parse('1 + sqrt(2)'))\n(a * a, a.inverse(), (a**2).to_expr())", "%ws\nnumberField(sqrt(2))"]},
          algorithms=NF_CREDITS, related=["primitive_element", "factor_over"]),
    entry("splitting_field", [("splitting_field(p, x=None, max_degree=24)", "the splitting field of p over Q as a number field.")],
          module="wolfsymb.numberfield", aliases=["splittingField"], guides=G, setup=SETUP, returns="NumberField",
          details=["Roots of the irreducible factors of degree above one are adjoined one at a time, refactoring over the growing field, until p splits; a field of degree above `max_degree` raises an error. The attribute `roots` lists the roots as field elements."],
          examples={"Basic examples": ["K = splitting_field(parse('x^3 - 2'))\n(K.degree, K.minimal_polynomial())", "splitting_field(parse('x^4 + 1')).degree", "%ws\nsplittingField(x^3 - 2)"],
                    "Options": ["# x: the variable of p; max_degree: the largest field degree allowed:",
                                "splitting_field(parse('x^3 - 2'), x=parse('x'), max_degree=6).degree"]},
          algorithms=NF_CREDITS, related=["factor_over", "primitive_element"]),
]
