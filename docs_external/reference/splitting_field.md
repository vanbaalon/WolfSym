# splitting_field

> `splitting_field(p, x=None, max_degree=24)`  
> the splitting field of p over Q as a number field.

*Module:* `wolfsymb.numberfield`

## Details

- Roots of the irreducible factors of degree above one are adjoined one at a time, refactoring over the growing field, until p splits; a field of degree above `max_degree` raises an error. The attribute `roots` lists the roots as field elements.

## Examples

### Basic examples

```python
K = splitting_field(parse('x^3 - 2'))
(K.degree, K.minimal_polynomial())
```
```text
= (6, x^6 + 108)
```

```python
splitting_field(parse('x^4 + 1')).degree
```
```text
= 4
```

```ws
splittingField(x^3 - 2)
```
```text
{root(x^3 - 2, 1) + 2 * root(x^3 - 2, 2), x^6 + 108}
```

### Options

x: the variable of p; max_degree: the largest field degree allowed:


```python
splitting_field(parse('x^3 - 2'), x=parse('x'), max_degree=6).degree
```
```text
= 6
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` |  |
| `max_degree` | int | `24` | The splitting field of the polynomial ``p`` over Q (degree at most ``max_degree``, default 24) as a :class:`NumberField` with a primitive element; its attribute ``roots`` lists the roots as field elements. |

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

[`factor_over`](factor_over.md) · [`primitive_element`](primitive_element.md)

## Guides

[Number fields and factoring over extensions](guide-number-fields.md)
