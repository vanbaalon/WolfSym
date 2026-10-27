"""Exact algebraic numbers: root objects, minimal polynomials, root reduction (core plan C1a)."""
from build_reference import entry

G = ["algebraic-numbers"]
SETUP = "from wolfsymb import *\nfrom wolfsymb.algebraic import *\nx = symbol('x')"
GUIDE = dict(name="algebraic-numbers", title="Algebraic numbers and root objects",
             summary="Exact algebraic numbers on FLINT qqbar: the root(poly, k) object in Mathematica's Root order, minimal polynomials, reduction of radical and root expressions to one number, and exact roots of polynomials. A root is an expression root(k, c0, ..., cn) of integers, so it is hashed, serialised and combined like any other expression.",
             sections=[("Root objects", ["root", "roots"]), ("Reduction", ["minimal_polynomial", "root_reduce"])])

ORDER = ("The roots of a polynomial are numbered as Mathematica's Root: real roots first in increasing order, then the "
         "non-real roots by real part and then imaginary part, so a conjugate pair is consecutive and the root with "
         "negative imaginary part comes first.")
ERR = {"E_UNSUPPORTED_DOMAIN": "the expression is not algebraic (a symbol, pi, exp(1), a non-rational power), the polynomial has no rational coefficients, the index is out of range, or a result would exceed the degree limit 512"}

GUIDE["tutorial"] = """
A physicist meets algebraic numbers as eigenvalues and thresholds: the mass-squared eigenvalues of a mixing
matrix, a pole position, a critical coupling. They are exact roots of a polynomial with rational coefficients,
so they can be compared, reduced and checked for equality without floating point.

```python
from wolfsymb import *
from wolfsymb.algebraic import *
x = symbol("x")
minimal_polynomial(parse("sqrt(2) + sqrt(3)"), x)          # x^4 - 10 x^2 + 1: a threshold sqrt(s) = sqrt(m1^2) + sqrt(m2^2)
root_reduce(parse("sqrt(5 + 2*sqrt(6))") - parse("sqrt(2)") - parse("sqrt(3)"))   # 0: a nested radical is a sum of radicals
r = root(x**5 - x + 1, 1)                                    # the real root of an unsolvable quintic, as one exact object
root_n(r, 20)                                                # -1.1673039782614186843
```

See also: [Polynomial toolkit](guide-polytools.md) for resultants and exact real-root isolation,
[Radicals and Gamma ratios in simplify](guide-simplification-radicals-gamma.md) for denesting inside `simplify`,
and [Transcendental and radical equations](guide-transcendental-solve.md) for equations that are not polynomial.
"""

ENTRIES = [
    entry("root", [("root(poly, k)", "the k-th root of the polynomial poly (rational coefficients, one variable), as an exact algebraic number.")],
          module="wolfsymb.algebraic", aliases=["root"], guides=G, setup=SETUP, errors=ERR,
          returns="expression: a rational for a linear factor, otherwise root(k, c0, ..., cn)",
          details=[ORDER,
                   "poly need not be irreducible: it is factored and its distinct roots are counted together. The result is canonical: its coefficients are those of the irreducible factor, primitive with positive leading coefficient, so equal numbers give equal expressions. It prints as `root(k, c0, ..., cn)` in the kernel and in scripts (also accepted as input); `to_facet` gives `root(x^5 - x + 1, 1)` and `to_mathematica` gives `Root[#^5-#+1&, 1]`.",
                   "Arithmetic on roots stays symbolic (`root(...) + 1` is an ordinary sum); `root_reduce` evaluates it exactly. `N(e, digits)` returns a certified enclosure. Serialisation: `to_cbor` / `from_cbor`, and the kernel's own `serialize`."],
          examples={"Basic examples": ["r = root(x**5 - x + 1, 1)", "to_facet(r)", "to_mathematica(r)", "root_n(r, 15)", "# x names the variable explicitly:", "root(x**3 - 2, 1, x=x)", "%ws\nprint(root(x^3 + x + 1, 2))\nprint(N(root(x^5 - x + 1, 1), 15))"],
                    "Properties and relations": ["verify_root(x**5 - x + 1, root(x**5 - x + 1, 3))", "root(x**2 - 2, 2)", "from_cbor(to_cbor(root(x**5 - x + 1, 2))) == root(x**5 - x + 1, 2)"]},
          related=["roots", "root_reduce", "minimal_polynomial", "solve"]),
    entry("roots", [("roots(p, x, radicals=True)", "all roots of the polynomial p in x with multiplicities, exact, in root order.")],
          module="wolfsymb.algebraic", aliases=["roots"], guides=G, setup=SETUP, errors=ERR,
          returns="list of (root, multiplicity)",
          details=["Factors of degree 1 give rationals, degree 2 radicals, degrees 3 and 4 Cardano and Ferrari radicals (each checked exactly against the root; a formula with more than 700 leaves is replaced by the root object), and every other irreducible factor gives `root` objects. `radicals=False` gives root objects for degrees 3 and 4 as well. In scripts: `roots(p, x)` returns the roots, and `solve(eq, x, \"radicals\" -> false)` the same switch for `solve`.", ORDER],
          examples={"Basic examples": ["[to_facet(r) for r, m in roots(x**5 - x + 1, x)][:2]", "[to_facet(r) for r, m in roots(x**3 - 2, x)]", "%ws\nsolve(x^5 - x + 1 = 0, x)"],
                    "Options": ["[to_facet(r) for r, m in roots(x**3 + x + 1, x, radicals=False)]"]},
          related=["root", "solve"]),
    entry("minimal_polynomial", [("minimal_polynomial(expr, x)", "the minimal polynomial over the rationals of an algebraic number, in x.")],
          module="wolfsymb.algebraic", aliases=["minimalPolynomial"], guides=G, setup=SETUP, errors=ERR,
          returns="polynomial in x with primitive integer coefficients and positive leading coefficient",
          details=["The expression is built from rational numbers, `I`, rational powers, sums, products and `root` objects. FLINT qqbar computes the exact value; its degree is limited to 512. A transcendental or symbolic input (`pi`, `sqrt(y)`) raises `E_UNSUPPORTED_DOMAIN`.", "Mathematica: `MinimalPolynomial[expr, x]`."],
          examples={"Basic examples": ["minimal_polynomial(parse('sqrt(2) + sqrt(3)'), x)", "minimal_polynomial(parse('2^(1/3)'), x)", "%ws\nminimalPolynomial(sqrt(2) + sqrt(3), x)"]},
          related=["root_reduce", "root"]),
    entry("root_reduce", [("root_reduce(expr)", "expr with each algebraic subexpression replaced by one exact number.")],
          module="wolfsymb.algebraic", aliases=["rootReduce"], guides=G, setup=SETUP, errors=ERR,
          returns="expression",
          details=["An algebraic number comes back as a rational (degree 1), a radical `a + b sqrt(m)` or `a + b I sqrt(m)` (degree 2), or a single `root` of its minimal polynomial. Sums and products that mix symbols and algebraic numbers are reduced inside: the algebraic parts combine into one number. Nothing is reduced implicitly: unreduced arithmetic is cheaper and stays symbolic.", "Mathematica: `RootReduce`."],
          examples={"Basic examples": ["root_reduce(root(x**2 - 2, 2) - parse('sqrt(2)'))", "root_reduce(parse('1/(1 + sqrt(2))'))", "root_reduce(root(x**3 - 2, 1)**2)", "# degree_limit caps the degree of the minimal polynomial that is computed; sqrt(2) + sqrt(3) has degree 4:", "root_reduce(parse('sqrt(2) + sqrt(3)'), degree_limit=2)", "root_reduce(parse('sqrt(2) + sqrt(3)'), degree_limit=4)", "%ws\nrootReduce(root(x^2 - 2, 2) - sqrt(2))"]},
          related=["minimal_polynomial", "root"]),
]
