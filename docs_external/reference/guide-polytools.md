# Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation

The polynomial operations of a computer algebra system beyond expansion and factorisation: quotient and remainder,
gcd and lcm (also modulo a prime), resultants and subresultant chains, reduction by a list of polynomials in a
monomial order, square-free factorisation, functional decomposition, interpolation and exact isolation of the real
roots of a univariate polynomial by rational intervals.

## Division and reduction

- [`polynomial_quotient`](polynomial_quotient.md) — the quotient of the division of p by q in x.
- [`polynomial_remainder`](polynomial_remainder.md) — the remainder of the division of p by q in x.
- [`polynomial_quotient_remainder`](polynomial_quotient_remainder.md) — the pair (quotient, remainder) of the division of p by q in x.
- [`polynomial_reduce`](polynomial_reduce.md) — (quotients, remainder) of the division of f by the list polys, in lex order.

## gcd and lcm

- [`polynomial_gcd`](polynomial_gcd.md) — the monic gcd of two polynomials over Q (multivariate).
- [`polynomial_lcm`](polynomial_lcm.md) — the monic least common multiple of two polynomials over Q (multivariate).
- [`gcd_poly`](gcd_poly.md) — the monic greatest common divisor of two polynomials over Q, or over Q(i) when a coefficient is non-real.

## Resultants

- [`resultant`](resultant.md) — the resultant of two polynomials with respect to x.
- [`discriminant`](discriminant.md) — the discriminant of a polynomial with respect to x.
- [`subresultants`](subresultants.md) — the principal subresultant coefficients [psc_0, ..., psc_(n-1)], n = min(deg f, deg g); psc_0 is the resultant.

## Structure

- [`factor_square_free`](factor_square_free.md) — f as a constant times pairwise coprime square-free factors raised to their multiplicities.
- [`decompose`](decompose.md) — the complete functional decomposition [g1, ..., gk] with f = g1(g2(...gk(x))).
- [`interpolating_polynomial`](interpolating_polynomial.md) — the polynomial of degree below n through the values at x = 1, ..., n.

## Real roots

- [`root_intervals`](root_intervals.md) — the real roots of p as disjoint rational isolating intervals with multiplicities, increasing.

## Tutorial

```python
from wolfsymb import *
x, y, a = symbols("x y a")
polynomial_quotient_remainder(x**3 + 2*x + 1, x**2 - 1, x)   # (x, 3*x + 1)
polynomial_gcd(x**2 - 1, x**2 + 2*x + 1)                     # x + 1
subresultants(x**3 + x + 1, x**2 - 2, x)                     # [-17, 3]
factor_square_free(x**5 + x**4 - x - 1)                      # (x^3 - x^2 + x - 1)*(x + 1)^2
decompose(x**4 + x**2 + 1, x)                                # [x^2 + x + 1, x^2]
root_intervals(x**2 - 2, x)                                  # [-2, -1] and [1, 2], exact
resultant(x**2 - 2*x + a, x**2 - a, x)                       # eliminate x: the condition for a common root, e.g. a degenerate threshold
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) for exact roots and
[Transcendental and radical equations](guide-transcendental-solve.md).
