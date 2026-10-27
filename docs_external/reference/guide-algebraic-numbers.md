# Algebraic numbers and root objects

Exact algebraic numbers on FLINT qqbar: the root(poly, k) object in Mathematica's Root order, minimal polynomials, reduction of radical and root expressions to one number, and exact roots of polynomials. A root is an expression root(k, c0, ..., cn) of integers, so it is hashed, serialised and combined like any other expression.

## Root objects

- [`root`](root.md) — the k-th root of the polynomial poly (rational coefficients, one variable), as an exact algebraic number.
- [`roots`](roots.md) — all roots of the polynomial p in x with multiplicities, exact, in root order.

## Reduction

- [`minimal_polynomial`](minimal_polynomial.md) — the minimal polynomial over the rationals of an algebraic number, in x.
- [`root_reduce`](root_reduce.md) — expr with each algebraic subexpression replaced by one exact number.

## Tutorial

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
