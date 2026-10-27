# primitive_element

> `primitive_element(generators)`  
> a primitive element of Q(a1, a2, ...) with each ai as a polynomial in it.

*Module:* `wolfsymb.numberfield`

## Details

- theta = a1 + c2 a2 + ..., with small integers ci; `expressions` gives each ai as a polynomial in x standing for theta, checked exactly with qqbar.

## Examples

### Basic examples

```python
pe = primitive_element([parse('sqrt(2)'), parse('sqrt(3)')])
(pe.theta, pe.minimal_polynomial, pe.expressions)
```
```text
= (sqrt(2) + sqrt(3), x^4 - 10 * x^2 + 1, [x^3 / 2 - 9 * x / 2, 11 * x / 2 - x^3 / 2])
```

```ws
primitiveElement(sqrt(2), sqrt(3))
```
```text
{sqrt(2) + sqrt(3), x^4 - 10 * x^2 + 1, {x^3 / 2 - 9 * x / 2, 11 * x / 2 - x^3 / 2}}
```

## Returns

PrimitiveElement (theta, minimal_polynomial, expressions)

## Algorithms and credits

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

## Related functions

[`number_field`](number_field.md) · [`minimal_polynomial`](minimal_polynomial.md)

## Guides

[Number fields and factoring over extensions](guide-number-fields.md)
