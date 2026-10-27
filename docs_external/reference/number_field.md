# number_field

> `number_field(alpha)`  
> the field Q(alpha) with element arithmetic.

*Module:* `wolfsymb.numberfield`

## Details

- Attributes: `degree`, `theta`, `minimal_polynomial()`, `generators`. `K.element(expr)` gives an element supporting `+ - * / **`, `inverse()`, `to_expr()`, `embedding()` (the exact qqbar value) and `minimal_polynomial()`.

## Examples

### Basic examples

```python
K = number_field([parse('sqrt(2)'), parse('sqrt(3)')])
(K.degree, K.minimal_polynomial())
```
```text
= (4, x^4 - 10 * x^2 + 1)
```

```python
K = number_field(parse('sqrt(2)'))
a = K.element(parse('1 + sqrt(2)'))
(a * a, a.inverse(), (a**2).to_expr())
```
```text
= (2 * sqrt(2) + 3, sqrt(2) - 1, 2 * sqrt(2) + 3)
```

```ws
numberField(sqrt(2))
```
```text
NumberField(sqrt(2); degree 2)
```

## Returns

NumberField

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

[`primitive_element`](primitive_element.md) · [`factor_over`](factor_over.md)

## Guides

[Number fields and factoring over extensions](guide-number-fields.md)
