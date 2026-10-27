"""Denesting radicals, rationalising denominators and Gamma ratios (core plan C1b-lite, C3.5)."""
from build_reference import entry

G = ["simplification-radicals-gamma"]
GAMMA_CREDITS = """
- Gamma arguments are grouped by class modulo the integers (integer symbols included) and each class is reduced to
  one reference Gamma; sums are compared in this normal form. Term-ratio view of hypergeometric terms: P. Paule and
  M. Schorn, *A Mathematica version of Zeilberger's algorithm for proving binomial coefficient identities*,
  J. Symbolic Comput. 20 (1995); M. Petkovsek, H. Wilf, D. Zeilberger, *A = B* (1996). Design ideas of SymPy's
  `combsimp`/`gammasimp` (BSD); no code taken.
"""
SETUP = "from wolfsymb import *\nx, y, a, b = symbols('x y a b')\nn = symbol('n', integer=True, positive=True)"
GUIDE = dict(name="simplification-radicals-gamma", title="Radicals and Gamma ratios in simplify",
             summary="Exact denesting of square and cube roots, canonical rationalisation of numeric algebraic denominators (with opt-in symbolic conjugates), and reduction of Gamma, factorial, binomial, pochhammer and beta ratios. All three run inside simplify (options denest, rationalize, gamma) and are available as functions; Mathematica's Simplify does none of them.",
             sections=[("Radicals", ["rationalize_denominator", "denest_radicals"]), ("Gamma functions", ["gamma_simplify"])])

GUIDE["tutorial"] = """
These tools tidy the radicals and Gamma functions that come out of loop and phase-space calculations: a threshold
written as sqrt(3 + 2 sqrt(2)), a denominator 1/(sqrt(x) + sqrt(y)), a ratio of Gamma functions with shifted
arguments. They run inside `simplify`, and each can be switched off by an option.

```python
from wolfsymb import *
x = symbol("x")
simplify(parse("sqrt(3 + 2*sqrt(2))"))                  # sqrt(2) + 1
simplify(parse("1/(1 + sqrt(2))"))                      # sqrt(2) - 1
gamma_simplify(gamma(x + 3) / gamma(x + 1))             # (x + 1)(x + 2)
gamma_simplify(gamma(x) * gamma(1 - x))                 # pi / sin(pi x)
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) for the exact value of a radical, and
[Special values](guide-special-values.md) for Gamma at half-integers.
"""

ENTRIES = [
    entry("rationalize_denominator", [("rationalize_denominator(expr, symbolic=False, report=False)", "write numeric algebraic denominators over a rational denominator.")],
          module="wolfsymb.denest", aliases=["rationalizeDenominator"], guides=G, setup=SETUP,
          returns="expression, or {'value', 'conditions'} with report=True",
          details=["Numeric subexpressions built from rationals, I, sums, products, integer powers and rational powers of positive rationals are written in the power basis of Q(radicals, i): `(c0 + c1 m1 + ...)/D` with an integer D. The inverse of the denominator is found by linear algebra over Q on the power basis, so any number of radicals, cube and higher roots, and I are covered, and the numerator is expanded in the same field: `(sqrt(2)+1)/(sqrt(2)-1)` is `3 + 2 sqrt(2)` and `1/(sqrt(2)-1) + 1/(sqrt(2)+1)` is `2 sqrt(2)`.",
                   "With `symbolic=True` a sum with square-root terms in a denominator is multiplied by its conjugate (repeatedly): `1/(sqrt(x)+sqrt(y)) -> (sqrt(x)-sqrt(y))/(x-y)`. The new denominator can vanish where the original did not, so `report=True` lists `new_denominator != 0`.",
                   "`simplify` does the numeric part always (option `rationalize`: None or 'numeric' default, True or 'always' adds the symbolic part, False turns it off)."],
          examples={"Basic examples": ["rationalize_denominator(parse('1/(1 + sqrt(2))'))", "rationalize_denominator(parse('1/(sqrt(2) + sqrt(3) + sqrt(5))'))", "rationalize_denominator(parse('1/(1 + I*sqrt(3))'))", "%ws\nrationalizeDenominator(1/(1 + 2^(1/3)))"],
                    "Cube roots and combined fractions": ["rationalize_denominator(parse('1/(2^(2/3) + 2^(1/3) + 1)'))", "rationalize_denominator(parse('1/(sqrt(2) - 1) + 1/(sqrt(2) + 1)'))"],
                    "Symbolic radicals": ["rationalize_denominator(parse('1/(sqrt(x) + sqrt(y))'), symbolic=True, report=True)", "simplify(parse('1/(a + sqrt(b))'), rationalize=True)"]},
          related=["denest_radicals", "simplify", "root_reduce"]),
    entry("denest_radicals", [("denest_radicals(expr, larger=False, seconds=3.0)", "replace nested roots (orders 2 to 6) of numeric algebraic numbers by denested forms.")],
          module="wolfsymb.denest", impl="wolfsymb.denest.denest", aliases=["denest"], guides=G, setup=SETUP,
          returns="expression",
          algorithms="""
- Square roots: A. Borodin, R. Fagin, J. Hopcroft, M. Tompa, *Decreasing the nesting depth of expressions involving
  square roots*, J. Symbolic Comput. 1 (1985); R. Zippel, *Simplification of expressions involving radicals*,
  J. Symbolic Comput. 1 (1985); S. Landau, *Simplification of nested radicals*, SIAM J. Comput. 21 (1992) and
  *How to tangle with a nested radical*, Math. Intelligencer 16 (1994). Equality of sums of radicals is decided
  exactly (cf. J. Blomer, *Computing sums of radicals in polynomial time*, FOCS 1991) with the power-basis field
  arithmetic here and FLINT qqbar.
- Higher roots: integer-relation search (Ferguson-Bailey PSLQ, 1992, via mpmath) for the root as a combination of
  power-basis monomials, then exact verification by powering in the field.
""",
          details=["`sqrt(a + b sqrt(c))` is denested when `a^2 - b^2 c` is a square in the base field, giving `sqrt((a+d)/2) +- sqrt((a-d)/2)`; the recursion over the multiquadratic field also finds `sqrt(2)+sqrt(3)+sqrt(5)` for `sqrt(10 + 2 sqrt(6) + 2 sqrt(10) + 2 sqrt(15))`. A cube root of `a + b sqrt(c)` is denested by the Cardano criterion (`(2 + sqrt(5))^(1/3) = (1 + sqrt(5))/2`). The sign is chosen so that the result is the principal value: `sqrt(3 - 2 sqrt(2)) = sqrt(2) - 1`.",
                   "A result is kept only when it is exactly the same number (squared or cubed in the field, the principal branch fixed by a 70-digit evaluation, and compared with FLINT qqbar) and has no more leaves than the input. `sqrt(1 + sqrt(2))` and `sqrt(2 + sqrt(3))` stay. Radicands with symbols are left alone. Roots of order 3 to 6 of a nested radical whose root stays in the field generated by its radicals are found by an integer-relation search and proved by exact powering: `(17 + 12 sqrt(2))^(1/4) = 1 + sqrt(2)`, `(9 + 4 sqrt(5))^(1/6) = (1 + sqrt(5))/2`. Ramanujan-type cube roots whose result has more leaves than the input (`(2^(1/3) - 1)^(1/3) = (2^(2/3) 3^(1/3) + 3^(1/3) - 6^(1/3))/3`) need the option `larger=True`. An explicit call also searches the field widened by the prime factors of the order (Ramanujan's `3^(1/3)`) and spends at most `seconds` (default 3) on the integer-relation search; `simplify` uses only a cheap tier (bases of at most 12 monomials, about 40 ms for a radical that does not denest) and remembers failed searches. Open: roots that need an extension beyond the radicals of the input and the prime factors of the order."],
          examples={"Basic examples": ["denest_radicals(parse('sqrt(3 + 2*sqrt(2))'))", "denest_radicals(parse('sqrt(3 - 2*sqrt(2))'))", "denest_radicals(parse('sqrt(12 + 2*sqrt(35))'))", "denest_radicals(parse('(2 + sqrt(5))^(1/3)'))", "denest_radicals(parse('(17 + 12*sqrt(2))^(1/4)'))", "denest_radicals(parse('(2^(1/3) - 1)^(1/3)'), larger=True)", "%ws\ndenest(sqrt(5 + 2*sqrt(6)))"],
                    "Cases that do not denest": ["denest_radicals(parse('sqrt(1 + sqrt(2))'))", "denest_radicals(parse('sqrt(2 + sqrt(3))'))"],
                    "In simplify": ["simplify(parse('sqrt(3 + 2*sqrt(2))'))", "simplify(parse('sqrt(3 + 2*sqrt(2))'), denest=False)"]},
          related=["rationalize_denominator", "simplify", "root_reduce"]),
    entry("gamma_simplify", [("gamma_simplify(expr, report=False, beta=False)", "reduce ratios and products of Gamma, factorial, binomial, pochhammer and beta.")],
          module="wolfsymb.gammasimp", aliases=["gammaSimplify"], guides=G, setup=SETUP,
          returns="expression, or {'value', 'conditions', 'removable'} with report=True",
          details=["Factors are collected by argument class: `Gamma(S + c)` and `Gamma(S + c')` share a class when the non-constant parts agree and c - c' is an integer (or a combination of integer symbols). Inside a class every factor becomes a rational function times one reference Gamma, chosen to give the smallest result: `Gamma(x+3)/Gamma(x+1) = (x+1)(x+2)`, `n!/(n-2)! = n(n-1)`, `Gamma(x+n)/Gamma(x) = pochhammer(x, n)` for an integer symbol n known to be nonnegative.",
                   "Across classes: reflection `Gamma(z)Gamma(1-z) = pi/sin(pi z)` (also `Gamma(1/2+x)Gamma(1/2-x) = pi/cos(pi x)`), duplication `Gamma(z)Gamma(z+1/2) = 2^(1-2z) sqrt(pi) Gamma(2z)` and, with `beta=True`, `Gamma(a)Gamma(b)/Gamma(a+b) = beta(a,b)` (off by default because `beta` has no numerical evaluator). `beta(a, b)`, `binomial` and `pochhammer` are expanded through Gamma when that cancels. In sums, `polygamma(m, x+n)` terms of one class go to the smallest shift.",
                   "The identities hold wherever the input is defined. At a pole of an input factor the reduced rational function is the limit, so the point is removable; `report=True` lists the poles (`conditions`) and `simplify(..., report=True)` keeps the full pole conditions of the input in `required_conditions`."],
          examples={"Basic examples": ["gamma_simplify(parse('Gamma(x+1)/Gamma(x)'))", "gamma_simplify(parse('Gamma(x+3)/Gamma(x+1)'))", "gamma_simplify(parse('factorial(m)/factorial(m-2)'))", "gamma_simplify(gamma(x + n)/gamma(x))", "# symbolic integer n, and sums that collapse:", "gamma_simplify(parse('binomial(2*n, n)/binomial(2*n - 2, n - 1)'))", "gamma_simplify(parse('pochhammer(1, n) - factorial(n)'))", "gamma_simplify(parse('beta(a, b) - beta(b, a)'))", "# facts= supplies the integrality and sign of a symbol that carries no flags:", "k = symbol('k')\ngamma_simplify(gamma(x + k)/gamma(x))", "k = symbol('k')\ngamma_simplify(gamma(x + k)/gamma(x), facts=Assumptions('element(k,integers) && k>=0'))", "%ws\ngammaSimplify(Gamma(x + 1)/Gamma(x))"],
                    "Reflection and duplication": ["gamma_simplify(parse('Gamma(x)*Gamma(1 - x)'))", "gamma_simplify(parse('Gamma(x)*Gamma(x + 1/2)'))", "gamma_simplify(parse('Gamma(a)*Gamma(b)/Gamma(a + b)'), beta=True)"],
                    "Conditions": ["gamma_simplify(parse('Gamma(x+1)/Gamma(x)'), report=True)", "simplify(parse('Gamma(x+1)/Gamma(x)'), report=True)['required_conditions']"]},
          algorithms=GAMMA_CREDITS,
          related=["simplify", "polygamma"]),
]
